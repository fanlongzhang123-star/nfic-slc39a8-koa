import os
import gzip
import struct
import zlib
import time
import threading
import requests

_thread_local = threading.local()


def _get_session():
    if not hasattr(_thread_local, "session"):
        _thread_local.session = requests.Session()
    return _thread_local.session


def fetch_range(url, start, end, max_chunk=192 * 1024, retries=12):
    """Fetch exact byte range [start, end] inclusive using chunked Range requests."""
    out = bytearray()
    pos = start
    while pos <= end:
        chunk_end = min(end, pos + max_chunk - 1)
        ok = False
        for att in range(retries):
            try:
                sess = _get_session()
                headers = {"Range": f"bytes={pos}-{chunk_end}"}
                if att >= 2:
                    headers["Connection"] = "close"
                    _thread_local.session = requests.Session()
                r = sess.get(url, headers=headers, timeout=(5, 12))
                if r.status_code in (200, 206):
                    data = r.content
                    if r.status_code == 200:
                        data = data[pos : chunk_end + 1]
                    if len(data) == 0:
                        raise IOError("Empty response")
                    out.extend(data)
                    pos += len(data)
                    ok = True
                    break
            except Exception:
                time.sleep(0.4 * (att + 1))
        if not ok:
            raise RuntimeError(f"Failed fetching bytes {pos}-{chunk_end} from {url}")
    return bytes(out)


def head_length(url, retries=10):
    for att in range(retries):
        try:
            r = requests.head(url, timeout=(5, 12))
            if r.status_code == 200 and "Content-Length" in r.headers:
                return int(r.headers["Content-Length"])
        except Exception:
            time.sleep(0.5 * (att + 1))
    for att in range(retries):
        try:
            r = requests.get(url, headers={"Range": "bytes=0-0"}, timeout=(5, 12))
            if "Content-Range" in r.headers:
                return int(r.headers["Content-Range"].split("/")[-1])
        except Exception:
            time.sleep(0.5 * (att + 1))
    raise RuntimeError(f"Could not determine Content-Length for {url}")


def download_small_file(url, out_path, chunk_size=192 * 1024):
    total = head_length(url)
    if os.path.exists(out_path) and os.path.getsize(out_path) == total:
        return out_path
    existing = os.path.getsize(out_path) if os.path.exists(out_path) else 0
    mode = "ab" if 0 < existing < total else "wb"
    pos = existing if mode == "ab" else 0
    with open(out_path, mode) as f:
        while pos < total:
            end = min(total - 1, pos + chunk_size - 1)
            f.write(fetch_range(url, pos, end, max_chunk=chunk_size))
            pos = end + 1
    return out_path


def decompress_bgzf_stream(raw_bytes):
    out = bytearray()
    pos = 0
    n = len(raw_bytes)
    while pos + 18 <= n:
        if raw_bytes[pos : pos + 2] != b"\x1f\x8b":
            break
        xlen = struct.unpack_from("<H", raw_bytes, pos + 10)[0]
        bsize = None
        sub_pos = pos + 12
        sub_end = pos + 12 + xlen
        while sub_pos + 4 <= sub_end:
            si1, si2, slen = struct.unpack_from("<BBH", raw_bytes, sub_pos)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", raw_bytes, sub_pos + 4)[0] + 1
                break
            sub_pos += 4 + slen
        if bsize is None or pos + bsize > n:
            break
        cdata = raw_bytes[pos + 12 + xlen : pos + bsize - 8]
        out.extend(zlib.decompress(cdata, -zlib.MAX_WBITS))
        pos += bsize
    return bytes(out)


class TabixIndex:
    def __init__(self, tbi_path):
        with gzip.open(tbi_path, "rb") as f:
            data = f.read()
        mv = memoryview(data)
        assert mv[:4].tobytes() == b"TBI\x01", "Invalid TBI magic"
        n_ref, fmt, col_seq, col_beg, col_end, meta_char, skip, l_nm = struct.unpack_from("<iiiiiiii", mv, 4)
        self.col_seq = col_seq - 1
        self.col_beg = col_beg - 1
        self.col_end = (col_end - 1) if col_end > 0 else self.col_beg
        self.meta_char = chr(meta_char)
        offset = 36
        names_raw = mv[offset : offset + l_nm].tobytes().split(b"\x00")[:-1]
        self.names = [n.decode("utf-8") for n in names_raw]
        offset += l_nm

        self.bins = {}
        self.linear = {}
        for ref_i in range(n_ref):
            n_bin = struct.unpack_from("<i", mv, offset)[0]
            offset += 4
            ref_bins = {}
            for _ in range(n_bin):
                bin_id, n_chunk = struct.unpack_from("<Ii", mv, offset)
                offset += 8
                chunks = []
                for _ in range(n_chunk):
                    cnk_beg, cnk_end = struct.unpack_from("<QQ", mv, offset)
                    offset += 16
                    chunks.append((cnk_beg, cnk_end))
                ref_bins[bin_id] = chunks
            self.bins[self.names[ref_i]] = ref_bins

            n_intv = struct.unpack_from("<i", mv, offset)[0]
            offset += 4
            ioff = struct.unpack_from(f"<{n_intv}Q", mv, offset)
            offset += 8 * n_intv
            self.linear[self.names[ref_i]] = ioff

    @staticmethod
    def reg2bins(beg, end):
        end -= 1
        bins = [0]
        for k in range(1 + (beg >> 26), 2 + (end >> 26)):
            bins.append(k)
        for k in range(9 + (beg >> 23), 10 + (end >> 23)):
            bins.append(k)
        for k in range(73 + (beg >> 20), 74 + (end >> 20)):
            bins.append(k)
        for k in range(585 + (beg >> 17), 586 + (end >> 17)):
            bins.append(k)
        for k in range(4681 + (beg >> 14), 4682 + (end >> 14)):
            bins.append(k)
        return bins

    def get_byte_intervals(self, chrom, start_1based, end_1based):
        if chrom not in self.bins:
            alt = chrom.replace("chr", "") if chrom.startswith("chr") else "chr" + chrom
            if alt in self.bins:
                chrom = alt
            else:
                return [], chrom
        beg0 = max(0, start_1based - 1)
        end0 = end_1based
        ioff = self.linear[chrom]
        lin_idx = beg0 >> 14
        min_off = ioff[lin_idx] if lin_idx < len(ioff) else (ioff[-1] if ioff else 0)

        cand_chunks = []
        ref_bins = self.bins[chrom]
        for b in self.reg2bins(beg0, end0):
            if b in ref_bins:
                for cb, ce in ref_bins[b]:
                    if ce > min_off:
                        cand_chunks.append((max(cb, min_off), ce))
        if not cand_chunks:
            return [], chrom

        comp_ranges = sorted([(cb >> 16, ce >> 16) for cb, ce in cand_chunks])
        merged = [list(comp_ranges[0])]
        for s, e in comp_ranges[1:]:
            if s <= merged[-1][1] + 65536:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        return [(s, e) for s, e in merged], chrom


def read_header_http(bgzf_url):
    raw = fetch_range(bgzf_url, 0, 65535)
    dec = decompress_bgzf_stream(raw)
    return dec.decode("utf-8", errors="replace").splitlines()[0]


def query_tabix_http(bgzf_url, tbi_obj, header_cols, chrom, start_bp, end_bp):
    intervals, actual_chrom = tbi_obj.get_byte_intervals(str(chrom), int(start_bp), int(end_bp))
    if not intervals:
        return []
    rows = []
    for s, e in intervals:
        raw = fetch_range(bgzf_url, s, e + 65536)
        dec = decompress_bgzf_stream(raw)
        text = dec.decode("utf-8", errors="replace")
        for line in text.splitlines():
            if not line or line.startswith(tbi_obj.meta_char):
                continue
            parts = line.split("\t")
            if len(parts) < len(header_cols):
                continue
            try:
                pos = int(parts[tbi_obj.col_beg])
            except ValueError:
                continue
            if parts[tbi_obj.col_seq] == actual_chrom and start_bp <= pos <= end_bp:
                rows.append(parts[: len(header_cols)])
    return rows
