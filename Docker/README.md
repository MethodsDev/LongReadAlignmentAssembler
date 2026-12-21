# LRAA Docker images

Three images carry the LRAA checkout and are published per release, plus the
plain `lraa` name as an alias for the smallest. Two more carry only
dependencies: they hold no LRAA code, are published on their own cadence by
`build_docker.deps.sh`, and a release PULLS them rather than rebuilding them.

| image | Dockerfile | built by | contents |
|---|---|---|---|
| `lraa-base` | `Dockerfile.base` | `build_docker.deps.sh` | Python with pysam, networkx, intervaltree, tqdm, lmdb, psutil, numpy, igraph and leidenalg; samtools; htslib; minimap2; gffcompare; perl |
| `lraa-sc-base` | `Dockerfile.sc-base` | `build_docker.deps.sh` | `FROM lraa-base`, plus R with Seurat (CRAN) and presto, DropletUtils, tidyverse, edgeR, limma, DEXSeq and stageR, and pandas, scipy, matplotlib, seaborn, statsmodels, scikit-learn, pytest |
| `lraa-core` | `Dockerfile.core` | release scripts | `FROM lraa-base`, plus the LRAA checkout |
| `lraa-orf` | `Dockerfile.orf` | release scripts | `FROM lraa-base`, plus pyTransdecoder (in its own venv), gffread, diamond, the `blastp`/`makeblastdb` pair pyTD's `--blast-tool blastp` path runs, hmmer (`hmmsearch`/`hmmpress` for Pfam), and the LRAA checkout |
| `lraa-sc` | `Dockerfile.sc` | release scripts | `FROM lraa-sc-base`, plus the LRAA checkout. 37 lines |
| `lraa` | none | release scripts | the same digest as `lraa-core`, pushed under the plain name |

Registry: `us-central1-docker.pkg.dev/methods-dev-lab/lraa/`

We pay egress on every pull, so the plain `lraa` name has to be the cheapest
thing that can run an assembly. Someone who pulls it to assemble isoforms gets
422 MB instead of the 3.95 GB of R and ORF tools they will never invoke.
`docker tag` gives the two names one digest, so the alias costs no extra
storage and no extra build.

The plain name used to hold the combined image, through the 0.18.0 tags. Anyone
who needs the R stack should switch to `lraa-sc`; `lraa-core` covers
isoform discovery and quantification on its own.

## Layer order, and why lraa-base exists

The LRAA checkout is the final layer of every image. Docker keys a layer's
cache on its parent image id, so anything sitting above the checkout is
rebuilt whenever the pinned commit moves.

`lraa-sc` and `lraa-orf` used to build `FROM lraa-core`, which put the R and
TransDecoder layers above core's checkout. Bumping a version then recompiled
Seurat from source, and a release that changed nothing but a git SHA took an
hour. Building all three from a dependency-only base instead costs one small
layer per image.

The three published images therefore share `lraa-base` rather than deriving
from each other, so a workflow that mixes them still pulls the shared layers
once. What is no longer shared is the checkout itself, a few MB repeated in
each image, which is the price of the arrangement.

## Which image a task runs on

Sorted by what each task's `command` block actually executes.

| image | tasks |
|---|---|
| core | `LRAA_runner_task`; the five tasks in `LRAA.wdl` (`merge_GTFs`, `mergeQuantResults`, `mergeReadAssignmentSummaries`, `count_bam`, `filterBamToSecondaryRescue`); `partition_by_chromosome_task`; `normalize_bam_by_strand`; `partition_bam_by_cell_cluster`; `run_gffcompare`; `incorporate_gene_symbols_sc`; `merge_bams`; `validate_pre_normalized_inputs`; `lraa_merge_gtf_task`; the tar, pseudobulk-split, pseudobulk-matrix, read-summary and rDNA-mask tasks in `subwdls/LRAA_singlecell_tasks.wdl` |
| sc | `run_seurat_from_gene_sparseM`; `run_filter_good_cells`; `sc_build_sparse_matrices_from_tracking`; `sc_build_shard_sparse`; `merge_sc_shard_sparse`; `sc_build_gene_body_sparse`; `LRAA_sqanti_like_reads_eval_task`; the two `summarize_mult_samples` tasks; `RunSaturation` |
| orf | `LRAA_ORF_prediction_task` |

The core set is everything that runs LRAA, samtools, minimap2, gffcompare, perl
or plain-stdlib python. The sc set is every task that invokes `Rscript`, plus
the two python helpers that import pandas and scipy
(`util/sc/singlecell_tracking_to_sparse_matrix.py` and
`util/misc/read_FSM_and_identifiability_saturation_fit.py`).

Workflows expose the choice through inputs. `docker` names the core image
everywhere. `LRAA.wdl` (used by its single-cell mode) and the deprecated
`LRAA-singlecell.wdl` wrapper also declare `docker_sc`, and the wrapper passes
its value into `LRAA.wdl` so the nested single-cell tasks follow the caller
rather than a default a level down.

`LRAA-ORF-prediction.wdl` names the orf image, under the same `docker` input.
A workflow with two image inputs needs both set to override it: an unset one
keeps its `:latest` default, and half the run tests the last release.  The test
targets under `testing/` set them from one place, `testing/lraa_test_docker.mk`,
which names the core, sc and orf images and the tag they share.

## Tags

> **`:latest` is reserved for the current official public release.**
>
> It is not "the newest build", and it is not a development pointer. The release it
> names changes when a release is made; it is deliberately not written down as a
> number anywhere, because a second copy of the release state goes stale the first
> time someone releases without updating it.
>
> The guarantee covers all four repositories: **`lraa:latest`** (the plain alias
> for `lraa-core`, which public users pull) and `lraa-core`, `lraa-sc` and
> `lraa-orf`, which the wdl defaults name. `release_docker.OFFICIAL.sh` writes all
> four, and their `<version>` tags, from one build, so they always name the same release.
>
> `release_docker.OFFICIAL.sh` enforces this: it refuses unless `HEAD` equals
> `origin/main`, the released branch, AND `LRAA_v<version>` is a published GitHub
> release whose tag resolves to `HEAD`. The GitHub release is the decision; the
> images follow it. Never move `main` or publish a GitHub release just to get past
> these checks. **Do not hand-retag `:latest`** -- a
> `docker tag`/`docker push` pair bypasses that guard, which is exactly how it was
> moved by mistake once (see the note at the end of this section).
>
> To publish the commit you are on for testing, use `build_docker.testing.sh`,
> which writes `testing` and `<version>-testing`.

| tag | set by | built from | used by |
|---|---|---|---|
| `latest` | `release_docker.OFFICIAL.sh` | `git rev-parse HEAD`, refused unless it equals `origin/main` and is the published GitHub release `LRAA_v<version>` | defaults written inside the `.wdl` files, and every public caller |
| `<version>` from `VERSION.txt` | `release_docker.OFFICIAL.sh` | same build, same checks as `latest` | release pins -- a BARE version asserts a published release |
| `testing` | `build_docker.testing.sh` | `git rev-parse HEAD` | local WDL test targets, through `testing/lraa_test_docker.mk` |
| `<version>-testing` | `build_docker.testing.sh` | `git rev-parse HEAD` | testing that outlives the moving `testing` tag, e.g. runs dispatched to VMs |
| `<version>-<shortsha>` | `build_docker.testing.sh` (the `COMMIT_TAG`; never reused, since the commit is in the name) | `git rev-parse HEAD` | pinning a specific devel image for a benchmark, reattributable later; nothing moves it |

`build_docker.testing.sh` writes all three of the tags above in one build --
`testing`, `<version>-testing` and `<version>-<shortsha>` -- for each of
`lraa-core`, `lraa-sc` and `lraa-orf`. None is a release artifact, and because
they come out of the same build they cannot drift apart; only the release scripts
write `latest` or a bare version, and neither testing script touches the plain
`lraa` alias.

### The dependency images are pulled, not rebuilt

`Dockerfile.sc-base` carries ~2.3 GB of R: 862 MB of apt libraries, 1.02 GB of
Seurat and Bioconductor, 417 MB of scientific Python. It holds no LRAA code, so
cutting a release cannot change it.

It used to live inside `Dockerfile.sc`, above the checkout, which reused it only
while the local build cache held. Every release also rebuilt `lraa-base`, giving
it a new image id and invalidating every layer below `FROM` in `Dockerfile.sc`.
Inline cache could not prevent that: `BUILDKIT_INLINE_CACHE` records only a
build's FINAL stage, and `Dockerfile.base` is two-stage, so its `builder` stage
re-ran every time. MEASURED on the v0.34.0 testing build: 3583 s recompiling
Seurat on a machine that had compiled the same packages an hour earlier.

So the tiers are separate images with separate lifecycles:

- `build_docker.deps.sh` builds and pushes `lraa-base` and `lraa-sc-base`,
  together, when the packages in those two files change. It writes ONLY a dated
  tag (`YYYYMMDD`), never `:latest` -- that tag is reserved for official releases
  -- and then records the new tag in `DEPS_TAG.txt`. Commit that file to move
  devel onto the new set.
- `build_docker.testing.sh` and `release_docker.OFFICIAL.sh` `docker pull` the
  set named in `DEPS_TAG.txt` and build `FROM` it, so a commit is built against
  the dependency set it was tested with. Set `LRAA_DEPS_TAG=<YYYYMMDD>` to try
  another. They do not tag or push the dependency images: they did not build
  them. The dependency images' own `:latest` (the 20260909 set) is no longer read
  by any script.

MEASURED end to end, after `docker builder prune -af` with no local
`lraa-sc-base` image:

| step | result |
|---|---|
| full release build, all three images | **20 s** |
| R/Seurat compilation | none; 0 matching lines in the build log |

Against 3583 s for `lraa-sc` alone under the previous arrangement.

Devel work is tagged `<version>-testing` or `<version>-<shortsha>`, never a bare
version: a devel run needs an image it can name later, not a claim that the
version was released. Testing configures its image through the inputs JSON
(`testing/lraa_test_docker.mk`), so a devel build never needs `:latest` to move.

`testing` is a moving pointer: it names the last commit someone validated and is
overwritten as often as anyone runs the script. That is what the local test
targets want, since they are checking the tree in front of you.

`<version>-testing` exists for testing that has to remain identifiable after
`testing` has moved on -- a run dispatched to a VM, or two candidates compared
against each other. The suffix is the point: a bare version tag promises a
published release, and someone pulling `0.19.0` has no way to tell it was cut
mid-development. Production work uses a release tag, never either of these.

### What the registry actually holds, as of v0.44.1

The table above says what each tag means. What is published matches it, with the
exceptions below.

| repository | `:latest` serves | backed by a release? |
|---|---|---|
| `lraa`, `lraa-core`, `lraa-sc`, `lraa-orf` | the release on `origin/main` | yes |

Until v0.44.1 the three split repositories' `:latest` held 0.18.3-era digests
that no release backed, left in place until a release closed the 0.17.7-to-devel
gap. v0.44.1 was that release, and its `:latest` build repointed all four.

A bare `0.30.0` also exists in all five repositories, and is the same kind of
exception. `build_docker.versioned.sh` was run from devel before it had a release
gate, so it published one; the tags were deleted the same day as not naming a
release, and restored hours later while diagnosing a Terra failure whose reported
symptom -- every task stopped before its command ran -- is what an unpullable
image looks like. That turned out not to be the cause, but the lesson stands and
is why they are still there: DELETING A PUBLISHED TAG IS A BREAKING CHANGE to
whatever references it, and a naming convention is not sufficient reason. The
right move was to stop creating them, which the release gate now does, and to
leave the published one alone.

So `0.30.0` is reachable without being a release. Anything that must not be
broken by a tag operation should name a digest instead -- `<repo>@sha256:...`,
which the build scripts print for every image they push.

`lraa:testing` is a third case: it holds a 0.18.3-era digest and **no current
script writes it**. `build_docker.testing.sh` deliberately avoids the plain name,
so nothing will ever move it. Treat it as stale. `lraa-sc:0.18.3-sklearn` is a
hand-made tag outside this taxonomy from the same period.

### It has been moved by mistake once, which is why the guard exists

On 2026-09-01 a v0.30.0 devel build was published and the four split `:latest`
tags were hand-retagged to it with `docker tag` + `docker push`, on the incorrect
assumption that `:latest` meant "the newest build". That is precisely the move
the paragraph above rules out. The public `lraa:latest` was NOT affected -- the
retag loop named only the split repositories, and `build_docker.versioned.sh`
writes `lraa:<version>`, never `lraa:latest` -- so public users never resolved
devel code.

Restored the same day with `gcloud artifacts docker tags add`, server-side:

| tag | verified after restore |
|---|---|
| `lraa:latest` | `LRAA VERSION: v0.17.7` |
| `lraa-core:latest` | `LRAA VERSION: v0.18.3` |

The bare `0.30.0` tags created by the release script were converted to
`0.30.0-testing` and `0.30.0-<shortsha>` and the bare name deleted, since a bare
version asserts a published release. Two lessons are now enforced rather than
written down: `build_docker.latest.sh` (now `release_docker.OFFICIAL.sh`) refuses any commit that is not
`origin/main`, and the rule at the top of this section states what `:latest` is
for. Neither stops a hand-retag -- nothing can -- so the prohibition on
hand-retagging `:latest` is the part that has to be read.

### Finding out what is published

```bash
bash published_tags.sh              # lraa-core, 5 rows
bash published_tags.sh lraa-sc 10   # any repository, more rows
```

Each row is a registry entry with its digest and, resolved from git, the commit
its tag names:

```
0.31.0-03b9c9a,0.31.0-testing,testing  sha256:634d41111769  2026-09-02 03b9c9ad Bump to v0.31.0: ...
0.30.0-b105a80,0.30.0-testing          sha256:943dc1d2af02  2026-09-01 b105a802 Say which :latest ...
0.18.3,latest                          sha256:0dd578248e83  no commit in tag
```

Read the COMMIT column to find the newest code. The rows are ordered by
`UPDATE_TIME`, which is the last time the entry changed -- including a tag being
added or restored -- and NOT when the image was built. OBSERVED: restoring the
`0.30.0` tag lifted its entry above a newer build, and `0.30.0-b105a80` reported
the same minute as an 0.31.0 build made a day later. Sorting by it and taking the
top row is how you name older code while looking careful.

Two smaller traps the script also absorbs:

- The tag list is comma-joined INSIDE one field, so `--format=csv` cannot be
  parsed by splitting on commas. It reads json instead.
- `gcloud` user credentials are subject to Google Cloud session control and stop
  working unattended. On a GCE VM the attached service account has no such policy,
  so the script falls back to a metadata token and keeps answering; that path
  prints neither digests nor an order, because the registry v2 API returns
  neither, and it says so rather than implying a newest.

To learn what an image CONTAINS rather than what it is called, read the label --
the tag is a pointer and the label was stamped at build time:

```bash
docker inspect <image> --format '{{index .Config.Labels "org.opencontainers.image.revision"}}'
```

## Building

Two paths. Both build the commit you are sitting on; they differ in the tags
they write and in what they require:

```bash
cd Docker
bash build_docker.testing.sh      # testing, <version>-testing, <version>-<shortsha>
bash release_docker.OFFICIAL.sh   # <version> and latest -- official releases ONLY
```

**Default to `build_docker.testing.sh`.** Every build that is not an official
public release uses it -- including a version bump, a patch you want to try on
Terra, or "rebuild the dockers". Running the WDLs against `latest` tests the last
release, so it cannot fail on anything you have changed since.

`release_docker.OFFICIAL.sh` is for an official public release, and runs only
after `main` has been fast-forwarded to the release commit and the GitHub release
`LRAA_v<version>` has been published for it. It replaces `build_docker.versioned.sh`
and `build_docker.latest.sh`, which are now stubs that refuse and point here. On
2026-10-05 a version bump (0.44.2) was published as `:0.44.2` and `:latest` by
moving `main` to get past the older, main-only check; the GitHub-release check
exists so that cannot happen again.

All three build `lraa-base` first and pass it to the other builds as
`--build-arg LRAA_BASE_IMAGE=`, so the three published images are built against
the base just made rather than a stale local copy. The base is not pushed. The
version and the commit are passed as `--build-arg LRAA_VERSION=` and
`--build-arg LRAA_CO=`, so the SHA lives in one place instead of four
Dockerfiles that can drift apart.

All three ask git for the SHA, and all three refuse to build a commit GitHub
cannot serve: the Dockerfiles fetch the checkout by SHA, so an unpushed commit
fails several layers in with an error naming a tarball rather than the mistake.
The testing script additionally asserts the version the built image reports,
which catches a stale cached layer or a `VERSION.txt` that has drifted from the
`VERSION` in the `LRAA` script.

There is no pinned-SHA file. One existed, `Docker/LRAA_CO.txt`, and it drifted:
it named a 0.18.3-era commit while `VERSION.txt` said 0.19.0, so the release
scripts would have published 0.19.0 images built from code predating the
release. It also shipped inside every image as part of the checkout, where it
read like provenance while describing a different commit than the surrounding
code. A build now describes the tree it was run from, and the SHA it used is
recorded in each image twice: `ENV LRAA_CO`, and the OCI label
`org.opencontainers.image.revision` for reading without running the image.

Only the release scripts retag the core image as plain `lraa` and push that too,
so the alias never drifts from `lraa-core`. `testing` gets no such alias: the
plain name is what a pipeline that never named an image ends up pulling, and a
pre-release commit does not belong there.

A cold run takes about an hour, nearly all of it compiling Seurat from source
for `lraa-sc`. A run that only moves the commit takes
a few minutes, because the checkout is the last layer of every image. That is
what makes a per-commit testing build cheap enough to be routine.

### `docker inspect` on `:testing` is not proof that a local image is HEAD

The build scripts verify each of the three images' revision labels before pushing
any of them, and that verification is sound at the moment it runs. It says
nothing about the local tag a minute later.

`:testing` is a MOVING tag, and any concurrent consumer that pulls it reattaches
the local name. Observed on 2026-08-27: `build_docker.testing.sh` completed,
asserted all four labels against `64ce3fb0`, and pushed; a `miniwdl` run in a
DIFFERENT worktree that pins `lraa-core:testing` then pulled it -- while the
registry still served the previous build -- and the local `lraa-core:testing`
came to name an image stamped `d4aed737`, two commits behind. `lraa-sc`,
and `lraa-orf` were untouched, because that run only needed
core. The registry was never wrong. Only the local tag was.

So a rebuild concurrent with any `:testing`-following run is racy by
construction, and `docker inspect` on `:testing` is **not** sufficient evidence
that the local image matches HEAD -- it reads whichever image currently answers
to the name, which nothing prevents another process from changing. Confirm the
published tag against the immutable per-commit tag instead:

```bash
HEAD=`git rev-parse HEAD`; SHORT=`git rev-parse --short=7 HEAD`
for n in lraa-core lraa-sc lraa-orf; do
  for t in testing ${LRAA_VERSION}-${SHORT}; do
    docker manifest inspect -v <registry>/$n:$t |
      python3 -c 'import json,sys; print(json.load(sys.stdin)["Descriptor"]["digest"])'
  done
done
```

The two digests agreeing per image is the claim worth making: it is about the
registry, which the release consumes, and `${LRAA_VERSION}-<shortsha>` is never
reused, so nothing can move it. If the local tag has drifted, `docker pull
<registry>/<name>:testing` restores it from the registry.

All THREE images. Checking two and inferring the third is the same incomplete
check in miniature.

## Releasing a new version

1. Update `VERSION` in the top-level `LRAA` script and `Docker/VERSION.txt` to
   the same value.
2. Commit and push the code.
3. Validate the commit you just pushed before naming it a release: run
   `bash build_docker.testing.sh`, then the WDL test targets under `testing/`,
   which run against `:testing`. A green run against `:latest` would only tell
   you the previous release still works.
4. Run both release build scripts. They build the commit you just pushed and
   fetch it as
   `https://github.com/MethodsDev/LongReadAlignmentAssembler/archive/${LRAA_CO}.tar.gz`
   rather than cloning, so what ships is the tree you validated in step 3 --
   provided you have not committed anything since.
5. Confirm what shipped:

```bash
docker run --rm <registry>/lraa-core:<version> \
  bash -c 'LRAA --version; minimap2 --version'
```

## Adding a dependency

Put it in the smallest place that covers everything needing it. Anything
reachable from an `LRAA` run belongs in `Dockerfile.base`, since all three
published images run LRAA and each pays for the base. `Dockerfile.core` adds
nothing but the checkout, so a dependency put there would be missing from
`lraa-sc` and `lraa-orf`, which build from the base rather than from core.
Anything only an R script or a pandas/scipy helper needs belongs in
`Dockerfile.sc`; anything only ORF prediction needs belongs in `Dockerfile.orf`.

Two dependencies are load-bearing in ways the imports do not show, both found
by running the images rather than reading the source:

- `igraph` and `leidenalg` are imported under `try/except`, but
  `Transcript.recluster_transcripts_to_genes` raises without them on the default
  discovery path. They belong in the base, so that every image running LRAA has
  them.
- `pytest` is imported at module scope by `pylib/SQANTI_like_annotator.py`, so
  the image running the SQANTI-like task needs it.

The R layer in `Dockerfile.sc` ends by loading every package it
claims to install. Keep new packages in that list. `BiocManager::install` only
warns when a dependency fails to build, so without the check a layer can exit 0
having installed nothing. That is how `clustermole` was missing from every image
built before the check existed while the layer that installed it reported
success.

## What is deliberately absent

- `clustermole`, which needs GSVA, SpatialExperiment and magick, and so needs
  `libmagick++-dev`. Only `util/sc/notebook_templates/Seurat_get_cell_clusters.Rmd`
  loads it and no workflow renders that notebook. Add `libmagick++-dev` to the
  apt layer and the package back to the R list to restore it, at a cost of about
  250 MB.
- The GDAL, GEOS and PROJ stack, worth about 400 MB. No spatial R package is
  installed.
- `default-jre`. Nothing in the tree invokes java.
- Seurat's `Suggests`, worth about 620 MB and led by BPCells at 219 MB. Seurat
  installs with `dependencies = NA`.
- Most of NCBI BLAST+. pyTD's blastp path runs `blastp` and
  `makeblastdb`; the other thirty programs cost 619 MB and are never invoked.
- `libghc-zlib-dev`, a Haskell binding that drags in the 667 MB GHC toolchain.
  The C builds want `zlib1g-dev`.
- The repository's `testing/` fixtures, about 240 MB with the git pack that
  carries them. Only the repo's own Makefiles read them, from a host checkout.

## minimap2

Transcriptome read rescue realigns reads against local transcript sequences with
minimap2, and rescue is on by default. Every image installs it. If it is missing,
LRAA now exits at startup naming the setting that requires it rather than
skipping the rescue and reporting the smaller read count as the answer.
