# Publishing the code repository (GitHub + Zenodo) and inserting the DOI

This repository is a self-contained snapshot (`repo_public/`, 163 files, ~1.4 MB) of the analysis
code and the summary tables that back every number in the manuscript. It contains **no raw data**
and **no trajectories**. Follow the steps in order; only steps 2 and 3 need a browser login.

Placeholders to replace before the first public push:

- [ ] `LICENSE` — author names / institution (currently `[Author names to be completed]`)
- [ ] `README.md` → *Contact* section — corresponding author name, affiliation, e-mail
- [ ] `README.md` → *Citation* section — the Zenodo DOI placeholder (filled after step 3)

---

## 1. Create the local git repository

Run from the project root (Git Bash on Windows):

```bash
cd repo_public
git init
git add .
git commit -m "Analysis code and summary tables for the NFIC/SLC39A8 KOA study"
git branch -M main
```

Sanity checks before pushing:

```bash
git status --short | wc -l          # should be 0 after the commit
git ls-files | wc -l                # ~163 files
du -sh .git                         # a few MB at most
```

If `git commit` complains about identity, set it once:

```bash
git config --global user.name  "Your Name"
git config --global user.email "you@example.org"
```

## 2. Create the GitHub repository and push

1. Sign in to GitHub → **New repository**.
2. Name: `nfic-slc39a8-koa` (any name works; keep it descriptive and stable).
3. Visibility: **Public** (required for the Zenodo–GitHub integration and for the journal).
4. Do **not** initialise with README/.gitignore/LICENSE — the folder already has them.
5. Push:

```bash
git remote add origin https://github.com/<account>/nfic-slc39a8-koa.git
git push -u origin main
```

Authentication: if the push asks for a password, use a **personal access token** (GitHub →
Settings → Developer settings → Personal access tokens → Fine-grained token, scope `Contents: Read and write`)
as the password, or sign in through Git Credential Manager.

Verify: the repository page shows ~163 files, README renders, no file above a few hundred KB.

## 3. Mint the DOI through Zenodo

1. Go to <https://zenodo.org> → **Sign in with GitHub** → authorise.
2. Open <https://zenodo.org/account/settings/github/> → find `nfic-slc39a8-koa` → switch the toggle **ON**.
   (If the repository is missing, click *Sync now*.)
3. On GitHub create a release: **Releases → Draft a new release**
   - Tag: `v1.0.0`
   - Title: `Manuscript submission release`
   - Publish release.
4. Wait 1–3 minutes, then reload <https://zenodo.org/account/settings/github/> or the Zenodo record page.
   Zenodo mints **two** DOIs:
   - a **version DOI** for `v1.0.0` (cite this one in the manuscript),
   - a **concept DOI** that always resolves to the latest version.
5. Copy the version DOI in the form `10.5281/zenodo.XXXXXXX` and the repository URL.

Badge (optional, paste under the title in `README.md`):

```markdown
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
```

### If you would rather not use GitHub

Upload a zip of `repo_public/` directly: Zenodo → **New upload** → Upload type *Software* → add
`repo_public.zip` → fill Title/Authors/Description/Licence (MIT) → **Publish** → copy the DOI.
GitHub is still recommended, because the manuscript promises a public, browseable repository.

## 4. Insert the DOI back into the submission files

The merged *Availability of data and materials* sentence is paragraph **157** in both language files
and contains this placeholder:

`[GitHub/Zenodo repository URL and DOI to be inserted prior to submission]`

Replace it with, for example:

`https://github.com/<account>/nfic-slc39a8-koa and archived at Zenodo (DOI: 10.5281/zenodo.XXXXXXX)`

(z./中文版同一句：把方括号占位替换为 `https://github.com/<account>/nfic-slc39a8-koa，并在 Zenodo 归档（DOI: 10.5281/zenodo.XXXXXXX）`)

Checklist after the replacement:

- [ ] `01_Manuscript/Manuscript_EN_JTM_v18.docx` paragraph 157 updated
- [ ] `01_Manuscript/Manuscript_ZH_v16.docx` paragraph 157 updated
- [ ] `repo_public/README.md` → *Citation* section updated with the same DOI, then commit + push
- [ ] `04_Documents/Submission_Checklist.txt` item B checked (repository/DOI)
- [ ] copies re-synced: `submission_JTM/01_Manuscript_EN_JTM.docx`, `submission_JTM/01b_Manuscript_ZH.docx`,
      `manuscript_polished_EN_v18.docx`, `manuscript_polished_ZH_v16.docx`

The cover letter no longer promises a specific URL ("the analysis code and derived summary tables
accompany the submission"), so it needs no change once the DOI is inserted.

## 5. Versioning after the first release

- Do **not** move or force-push a tag that Zenodo has archived.
- For a later change, commit, create a new release (e.g. `v1.1.0`); Zenodo mints a new version DOI,
  and the concept DOI keeps resolving to the newest version.
- If the manuscript is revised, cite the version DOI matching the code actually used.

## 6. Troubleshooting

| Symptom | Fix |
|---|---|
| `git push` asks for a password and rejects it | use a personal access token as the password (see step 2) |
| Zenodo does not list the repository | re-check the toggle, click *Sync now*, confirm the repo is **public** |
| Release published but no DOI after 10 min | Zenodo only archives releases created **after** the toggle was enabled; delete and re-create the release |
| Repository unexpectedly large | `git ls-files -s | sort -k4 -n | tail`; remove the offending file, add it to `.gitignore`, `git rm --cached` |
| CRLF noise in diffs | `git config core.autocrlf false` before the first commit |

---

### Note on absolute paths

28 of the 100 scripts contain absolute paths from the authoring machine
(`d:\Antigravity-------01\ra_koa_study\...`); the full list is in
`data_dictionaries/ABSOLUTE_PATHS.md`. They are kept verbatim so the released code is byte-identical
to the code that produced the results. Replace them with `Path(__file__).resolve().parents[1]` if you
want to re-run the pipeline on another machine.
