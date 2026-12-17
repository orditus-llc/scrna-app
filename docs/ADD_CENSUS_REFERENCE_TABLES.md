# Prebuilt CELLxGENE Census Marker Tables via GitHub Actions and GitHub Releases

Status (2026-12-08): plan agreed, implementation in progress (see the checklist in section 3).
Scope agreed with the analyst: every human and mouse Census tissue, marker tables only for now.

Short summary:
1. **Build**: you click Run workflow on GitHub. It starts one job per tissue (107 in total), and each job runs your existing script to work out that tissue's marker genes from Census cells.
2. **Store**: each job uploads its small table to a draft GitHub release named census-2025-11-08. When every job has passed, you check the draft and publish it. After that it never changes.
3. **Ship**: when the server builds the Docker image, a new download script fetches that published release's tables into the image. They add under 10 MB.
4. **Use**: the app reads those tables from disk exactly as it does now. The Census marker check then runs for every tissue in the picker, not just CellTypist.
5. **Update**: about once a year, when Census puts out a new version, you change one date in params.py, run the workflow again, publish the new release, and deploy. Every app version in between reuses the same tables.

## Start here: what's left (handoff, 2026-12-08)

Branch `census-prebuilt-tables`. Steps 0–2 of section 3 are done: the build script is tested locally on
the largest tissue (human brain: 119 min, 4.9 GB) and on a tissue with no data (human saliva: no table,
exits cleanly). Read sections 1–2 first for the why; section 3 has the details for each step below.

1. **Write the workflow** `.github/workflows/build_census_tables.yml` (section 3, step 3; the YAML there
   is a sketch with two gaps to fill):
   - *Install step:* the same pinned packages as the `Dockerfile` (e.g. with `mamba-org/setup-micromamba`),
     then `pip install cellxgene-census==1.18.0 tiledbsoma==2.3.0`.
   - *`list` step:* a few lines of Python that print `tag=census-<CensusMarkerParams.release>` and
     `pairs=<JSON list of {"species", "tissue"}>` from `tissues.json` into `$GITHUB_OUTPUT`.
   - Suggested: an optional `workflow_dispatch` input to build only one tissue, so the first run can
     be a small, fast test (e.g. `mouse tongue`) before all 107.
2. **Merge the workflow to `main`.** GitHub only shows the **Run workflow** button for workflows on the
   default branch.
3. **Run it** (section 3, step 4): a one-tissue test first, then all. Fix and **Re-run failed jobs**
   until all are green. Jobs for tissues without enough data pass with "No table saved"; that's expected.
4. **Check and publish** the draft release `census-2025-11-08`. After publishing, never edit it.
5. **Write `scripts/download_census_tables.py`** (section 3,
   step 5): download the published release into `data/markers/census/2025-11-08/`, fail if it's missing
   or a draft. Test it locally, then the app's tissue picker should list most tissues under
   "Census reference ready". **Merge only after step 4.**
6. **Deploy** (`docs/UPDATING_DEPLOYMENT.md`) and check in the app (section 3, steps 6–7).
7. Optional, after deploy: in `app/srcts/components/ConfirmMetadata.tsx`, drop "yet" from the tissue
   picker's "No Census reference yet" group label and the note under it (with all tissues built, a
   missing table means Census has too little data, not that it's coming).

**Rules that keep this reproducible:**
- Never upload table files with `--clobber`, and never edit a published release. A mistake means a new
  tag (section 4).
- Keep the build's package pins identical to the `Dockerfile`'s.
- Don't change `CensusMarkerParams` (params.py) settings without a new release tag: the tables record
  the settings they were built with.
- Tick the checkboxes in section 3 as you go.

## 1. Architectural overview and goals

**Goal:** the deployed app should have a CELLxGENE Census marker table for every human and mouse tissue,
so the Cell Type Annotation marker check runs for every tissue a user can pick. Today the Docker image
ships with no Census tables (the Dockerfile skips `cellxgene-census`), so the marker check never runs on
the server and CellTypist's answer is the only one.

**What exists already:** the build and loading code.
- `scripts/build_census_markers.py <species> <tissue>` builds one table with
  `scrna_analysis/census_markers.py`. It reads only cell labels first, keeps cell types with ≥100 healthy,
  primary cells from ≥2 studies, samples 200 cells per type (fixed seed), and finds each type's top 50
  marker genes with a Wilcoxon test against the cell types it isn't related to in the Cell Ontology.
- It saves `data/markers/census/<release>/<species>_<tissue>.tsv.gz` plus a provenance `.json` (Census
  release, query, settings, cells and studies per type, ontology version, the table's SHA-256).
- `build_census_markers.py --tissues` saves `tissues.json`, Census's tissue list. The app's tissue picker
  reads it and checks which tissues have a table.
- The app reads these files from local disk and checks each table against its SHA-256.

**What's missing:** a place to run the build for all tissues, and a way to get the results into the
Docker image. The architecture has three parts:

1. **Build on GitHub Actions.** A manually started workflow runs the existing build script once per
   species + tissue, as a matrix of parallel jobs on GitHub's machines (4 CPUs, 16 GB RAM each).
2. **Store as a GitHub Release.** Each job uploads its two files to a release tagged
   `census-<release>` (e.g. `census-2025-11-08`). The release stays a **draft** until every job has
   passed. Then a person publishes it, and it is **never changed** after that.
3. **Download at Docker build time.** A new `scripts/download_census_tables.py` downloads the published
   release into `data/markers/census/<release>/`. The Dockerfile's existing `scripts/download_*.py`
   loop runs it automatically. The app reads the files exactly as it does today.

```
Census (S3) ──► GitHub Actions: 107 jobs, one per tissue ──► GitHub Release census-2025-11-08 (draft)
                                                                     │ a person checks and publishes
                                                                     ▼
              docker build: scripts/download_census_tables.py ──► data/markers/census/2025-11-08/
                                                                     │
                                                                     ▼
                                                 app reads local files (no change)
```

**Scope:** Census `2025-11-08` has **107 tissues: 71 human, 36 mouse**. All are built; there is no
hand-kept list. Rare tissues (saliva, scalp, …) mostly have no cell type that meets the ≥100 cells /
≥2 studies rule. They get no table, which is a correct result, not a failure.

### App releases and Census releases are separate

The Census release is a **data** release: it only holds the tables. App releases (`v1.0.2`, `v1.0.3`, …)
are separate GitHub releases with their own tags, as many as we like. They don't hold the tables.

What connects them is one line of code: `release` in `scrna_analysis/params.py`. Whatever app version
you build, its Docker image downloads the Census release that line names.

| App version | `release` in its `params.py` | Its Docker image gets |
| --- | --- | --- |
| v1.0.2 | `2025-11-08` | tables from `census-2025-11-08` |
| v1.0.3 (code changes only) | `2025-11-08` (unchanged) | the same tables from `census-2025-11-08` |
| v1.1.0 (new Census) | `2026-xx-xx` (bumped) | tables from `census-2026-xx-xx` |

So the Census tables are built once per Census version and reused by every app version until someone
bumps `release`. Old app versions keep pointing at the old Census release, so they can still be rebuilt
exactly. Census releases are created with `--latest=false`, so the repo page's "Latest" badge always shows
the newest app version, not a data release.

**Changing `release` does not start the workflow.** The workflow only runs when someone clicks
**Run workflow** in GitHub's Actions tab (`on: workflow_dispatch`). So a new Census version is four
manual steps (details in section 4):

1. Change `release` in `params.py` on a branch.
2. Click **Run workflow** on that branch: GitHub builds the tables into a draft `census-<new date>` release.
3. Check the draft and click **Publish**.
4. Merge, cut the next app release (e.g. v1.1.0) and deploy: its Docker build downloads the new tables.

Kept manual on purpose (decided 2026-12-08): it happens about once a year, each run is 107 jobs over
hours, an automatic trigger on `params.py` would also fire on unrelated edits to that file, and a person
has to check and publish the draft anyway.

## 2. Why this architecture fits our constraints

- **The shared server does no heavy work.** Census queries pull gigabytes and take minutes to hours.
  They run on GitHub's machines; the server only downloads the finished tables.
- **The tables are tiny.** About 100 KB each, under ~10 MB for all 107, in an image that is already
  several GB. So there's no need for on-demand downloading or caching; the image simply includes them.
- **The app never depends on GitHub or Census while running.** The tables are local files, read
  instantly, with no network failure point for users.
- **Reproducible.** One release per Census version, built by one code version with one set of
  settings, pinned packages (the Dockerfile's, plus `cellxgene-census==1.18.0`) and the newest Cell
  Ontology on build day (each table records which release). Published releases never change, so the same upload gets the same labels until
  we deliberately ship a new release. This is what the supervisor's
  [Census build plan](Census_reference_build_plan.md) requires.
- **No half-built data reaches users.** Drafts can't be downloaded publicly, and the download script
  fails the Docker build unless the release is published.
- **No extra accounts or secrets.** The workflow uses GitHub's built-in token. The org default is
  read-only; the workflow's `permissions: contents: write` raises it for this one workflow only.
- **Free.** The repo is public, so GitHub Actions minutes and release storage cost nothing.
- **Resumable.** One job per tissue, and each job skips a table that's already uploaded. If some jobs
  fail, **Re-run failed jobs** redoes only those.
- **Generated data stays out of Git history.** It lives in release assets; `data/` stays ignored.
- **Licensing is covered.** Census and the Cell Ontology are CC BY 4.0. Each table's provenance carries
  the citation, and both are listed in [licensing.md](licensing.md).

## 3. Implementation steps

### Step 0: prerequisites (done)

- [x] **Scope decided: all human and mouse tissues, marker tables only.**
      *Why:* the workflow needs a fixed answer to "what gets built". Building all 107 tissues means no
      list to maintain and every tissue in the picker gets a table if Census has enough data for it. The
      supervisor's plan also lists CellTypist models and pseudobulk tables; those are left for later so
      this first release stays small and checkable.
- [x] **Build environment confirmed:** the local `scrna` env has the Dockerfile's pins plus
      `cellxgene-census==1.18.0` and `tiledbsoma==2.3.0` (in `requirements.txt`), and `--tissues` runs.
      *Why:* the Wilcoxon scores and gene rankings can shift between scanpy/numpy/anndata versions. If
      GitHub built the tables with different versions than the app runs, the same data could give
      different markers. Matching pins make the build reproducible and match what the app was tested with.
- [x] **Cell Ontology: always the newest release** (team decision, 2026-12-10).
      `scripts/download_cell_ontology.py` checks the newest release's version and replaces an older
      local copy; each table's provenance records the release it was built with.
      *Why:* stays current with the ontology's corrections and new cell types without manual updates.
      *What it changes:* the ontology decides which cell types are "related" (a type is never compared
      against its own parent or children) and how labels roll up. Moving from 2026-06-08 to 2026-11-13
      left the tests and the PBMC 3k demo unchanged but changed 1 of 16 mouse brain clusters (Cajal-Retzius
      cell -> Unresolved: the newer "interneuron (sensu lato)" is now its parent, so it borrows interneuron
      marker genes). That borrowing is to be fixed separately.
- [ ] **To decide: keep the app's ontology and the tables' in step.** The tables are built on GitHub
      with the newest release on build day, but the Docker build downloads the ontology again from
      obolibrary.org. If a new release comes out in between, the app and its tables use different
      releases. Suggestion: the workflow uploads the `cl-basic.obo` it used to the same release, and the
      Docker build takes that copy.
- [x] **Licensing:** Census and Cell Ontology entries in `docs/licensing.md`.
      *Why:* the tables are published in a public GitHub release, which is redistribution. Both sources
      are CC BY 4.0, which allows that only with credit. The entries record the licence and citation.
- [x] **Org token: no org change needed** (see section 2).
      *Why:* uploading release files needs write access, and the `orditus-llc` default token is
      read-only. A workflow's own `permissions: contents: write` raises it for that workflow alone, so
      the safer read-only default stays for everything else.
- [x] **Memory fix** in `choose_cell_types` (`scrna_analysis/census_markers.py`).
      *Why:* the first human brain run was killed for running out of memory. The function made a
      lowercase copy of every one of brain's 18.5M cell labels (~7 GB) just to drop vague labels like
      "unknown". It now checks each of the ~300 distinct labels once (1.6 GB peak on a synthetic
      18.5M-cell table). Without this, the largest tissues would fail on GitHub's 16 GB machines too.

### Step 1: check the largest tissues fit (analyst, locally)

```bash
/usr/bin/time -v python scripts/build_census_markers.py human brain 2>&1 | tee brain.log
/usr/bin/time -v python scripts/build_census_markers.py human blood 2>&1 | tee blood.log
```

Pass: each finishes well within the 5-hour job limit (`Done in X minutes`) with `Maximum resident set size` well under
16,000,000 KB. If WSL kills the run near its own memory limit, raise it in `%USERPROFILE%\.wslconfig`
(`[wsl2]` / `memory=14GB`, then `wsl --shutdown`) and retry.

- [x] human brain (2026-12-08): 91 cell types, 119 min, 4.9 GB peak. Memory is fine; the time is why
      the job limit is 5 h, not 2 h.
- [x] human blood: skipped (2026-12-08). Brain is the largest tissue (29.0M cells vs 25.9M) with the
      same number of cell types (91), and passed with room to spare; the workflow run covers blood.

### Step 2: handle tissues with no qualifying cell type

Run `python scripts/build_census_markers.py human saliva` and see what happens when zero or one cell
types pass. Required behaviour: **save no table, print why, exit 0**, so the job succeeds and the
picker truthfully shows "no table". Add a test in `tests/test_census_markers.py`.

- [x] saliva run checked (2026-12-08): Census has 0 healthy saliva cells; the build crashed trying to
      test 0 cells.
- [x] fixed: with fewer than 2 usable cell types (or no markers found), `build_marker_table` skips the
      expression download, saves nothing, says why and returns None; the script exits 0. Test:
      `test_tissues_without_enough_cell_types_save_no_table`. Re-run on saliva: no table, exit 0.

### Step 3: add the workflow (`.github/workflows/build_census_tables.yml`)

- Started by hand (`workflow_dispatch`), never on push.
- Job `tissues`: install the env, run `--tissues`, create the draft release if it doesn't exist, upload
  `tissues.json`, and output the list of species/tissue pairs and the tag (from `CensusMarkerParams.release`).
- Job `build`: matrix over the pairs (`fail-fast: false`, `max-parallel: 10`, `timeout-minutes: 300`;
  107 jobs is under GitHub's 256-job limit). Each job installs the env, downloads the ontology, skips if
  its table is already on the release, builds, and uploads without `--clobber`.
- Environment: the Dockerfile's micromamba pins, then `pip install cellxgene-census==1.18.0 tiledbsoma==2.3.0`.

Sketch:

```yaml
name: Build Census marker tables
on: workflow_dispatch
permissions:
  contents: write
env:
  GH_TOKEN: ${{ github.token }}

jobs:
  tissues:
    runs-on: ubuntu-latest
    outputs:
      pairs: ${{ steps.list.outputs.pairs }}
      tag: ${{ steps.list.outputs.tag }}
    steps:
      - uses: actions/checkout@v4
      - # install pinned env (same pins as Dockerfile) + cellxgene-census
      - run: python scripts/build_census_markers.py --tissues
      - id: list  # tag from params.py; pairs = [{"species":"human","tissue":"blood"}, ...] from tissues.json
        run: python scripts/... >> "$GITHUB_OUTPUT"
      - run: |
          gh release view ${{ steps.list.outputs.tag }} || gh release create ${{ steps.list.outputs.tag }} --draft --latest=false \
            --title "Census marker tables ${{ steps.list.outputs.tag }}" --notes "Built by scripts/build_census_markers.py. Census data: CC BY 4.0."
          gh release upload ${{ steps.list.outputs.tag }} data/markers/census/*/tissues.json --clobber

  build:
    needs: tissues
    runs-on: ubuntu-latest
    timeout-minutes: 300  # human brain took ~2 h locally; GitHub's max is 360
    strategy:
      fail-fast: false
      max-parallel: 10
      matrix:
        include: ${{ fromJSON(needs.tissues.outputs.pairs) }}
    env:
      TAG: ${{ needs.tissues.outputs.tag }}
    steps:
      - uses: actions/checkout@v4
      - # install pinned env + cellxgene-census
      - run: python scripts/download_cell_ontology.py
      - name: Build unless already uploaded
        run: |
          name="${{ matrix.species }}_${{ matrix.tissue }}"; name="${name// /_}"
          if gh release view $TAG --json assets -q '.assets[].name' | grep -qx "$name.tsv.gz"; then exit 0; fi
          python scripts/build_census_markers.py ${{ matrix.species }} "${{ matrix.tissue }}"
          gh release upload $TAG data/markers/census/*/"$name".tsv.gz data/markers/census/*/"$name".json
```

`tissues.json` is the only file uploaded with `--clobber`, and only while the release is a draft.
A tissue with no table (step 2) uploads nothing and is rebuilt on every re-run; that's harmless.

- [x] workflow written and merged to `main` (2026-12-15)

### Step 4: run the workflow and publish the release

1. GitHub → **Actions** → *Build Census marker tables* → **Run workflow** on `main`.
2. If any jobs fail, open their logs, fix the cause, then **Re-run failed jobs**.
3. When every job is green, open the draft release `census-2025-11-08` and check it: `tissues.json`,
   plus a `.tsv.gz` and `.json` per tissue that has a table.
4. Click **Publish release**. Never edit or re-upload its files after this.

- [x] all jobs green (2026-12-15: 108 jobs, 47 min; 57 of 107 tissues have a table, 41 human + 16 mouse;
  the other 50 have too few cell types with ≥100 cells from ≥2 studies)
- [x] release published (2026-12-16, after checking every table's fingerprint, ontology version and contents)

### Step 5: add the download script (`scripts/download_census_tables.py`)

- Reads the tag from `CensusMarkerParams.release`.
- Fails with a clear message if the release is missing or still a draft.
- Downloads the tables, their `.json` files and `tissues.json` into a temporary folder, checks every table's
  SHA-256 and Census release, and only then moves them into `data/markers/census/<release>/` (other files
  there are kept). Anything wrong: nothing changes and the build stops with the reason.
- Doesn't install the release's `cl-basic.obo` yet (see "To decide" above).
- No Dockerfile edit: the `for s in scripts/download_*.py` loop picks it up.
- **Merge it only after step 4**, or every Docker build fails until the release is published.

- [x] script written and tested locally (2026-12-16: `tests/test_download_census_tables.py`; a real run installed all 57)
- [ ] merged

### Step 6: deploy

Follow [UPDATING_DEPLOYMENT.md](UPDATING_DEPLOYMENT.md). The Docker build re-runs the download step
because `scripts/` changed. If the build can't reach `github.com` or `objects.githubusercontent.com`,
that's a server network issue to raise.

- [ ] deployed

### Step 7: check it in the app

- The tissue picker shows tables for common tissues (blood, brain, lung, …).
- Run annotation on the PBMC 3k demo with human / blood: the Census marker check runs and the report
  names Census `2025-11-08` and the Cell Ontology version.

- [ ] checked

## 4. Maintenance: a new Census release (about yearly)

1. On a branch, change `release` in `scrna_analysis/params.py` (`CensusMarkerParams.release`; the app's
   `CensusReferenceParams.release` follows it).
2. Run the workflow on that branch. It builds a new draft release `census-<new release>`.
3. When every job is green, check and publish it.
4. Merge and deploy as usual. `scrna_analysis/` changed, so the Docker build downloads the new tables.

The old release stays on GitHub, so an older image or commit can still be rebuilt.

**Fixing a mistake in a published release:** never overwrite. Make a new tag (e.g. `census-2025-11-08.1`),
point the download script at it, and deploy.

**Docker cache:** the download step only re-runs when `scripts/` or `scrna_analysis/` change. That's
enough, because published releases never change and a new one always comes with a `params.py` change.

## 5. Why not the first draft

The first draft of this plan fetched tables from GitHub at runtime with a `/tmp` cache and computed them
with `gget.cellxgene`. Rejected because:
- `gget.cellxgene` downloads every matching cell's expression (millions of cells for blood or brain),
  far over 16 GB. The repo's build reads labels first and samples 200 cells per type.
- The app checks for tables on disk in several places (e.g. ~107 checks to draw the tissue picker), so
  runtime fetching would mean ~107 web requests per page and an app that breaks when GitHub is down.
- The tables are too small (~10 MB total) for disk use to matter.
- Overwriting release files (`--clobber`) and swallowing errors broke reproducibility and resuming.
