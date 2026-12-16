#!/bin/bash
#
# OFFICIAL RELEASE ONLY.  Publishes <version> and :latest for lraa, lraa-core,
# lraa-sc and lraa-orf -- what public users and the wdl defaults pull.
#
# For any other build, including "rebuild the dockers" after a version bump, use
#
#     bash build_docker.testing.sh    # testing, <version>-testing, <version>-<shortsha>
#
# A version bump is not a release.  A release is a PUBLISHED GitHub release named
# LRAA_v<version>; this script refuses until one exists for the commit you are on.
# Never move main or create the GitHub release just to get past these checks -- they
# are the decision, not an obstacle to it.

set -ex

# Newer Docker daemons reject old client API pins inherited from the shell.
# Clear any stale override so the installed client can negotiate its default.
unset DOCKER_API_VERSION

VERSION=`cat VERSION.txt`
# Must stay in step with the URL the Dockerfiles curl the checkout from; the
# reachability check below is worthless if it probes a different repository.
GITHUB_REPO=MethodsDev/LongReadAlignmentAssembler

# The checkout is the commit you are sitting on.  There is no pinned SHA file:
# one existed, and it drifted -- it named a 0.18.3-era commit while VERSION.txt
# said 0.19.0, so this script would have published 0.19.0 images containing code
# from before the release.  A build describes the tree it was run from, and the
# SHA is stamped into every image as ENV LRAA_CO and as an OCI revision label.
LRAA_CO=`git rev-parse HEAD`

# The Dockerfiles fetch the checkout by SHA from GitHub, so an unpushed commit
# does not build: the fetch 404s a few layers in, long after the expensive ones,
# and the error names a tarball rather than the mistake.  Worse, a SHA that
# happens to exist upstream but is not what you have locally builds something
# that is not your working tree.  Fail here instead.
# Retried, because the archive endpoint lags a push: a commit confirmed present
# by `git ls-remote` still 404s here for twenty to thirty seconds.  Failing on
# the first attempt turns "you pushed a moment ago" into "you did not push",
# which is the opposite of what this check is for.
# The commit must be pushed before it is built.  Not because the build fetches it
# -- it no longer does -- but because an image labelled with a commit nobody else
# can obtain is not reproducible.  Checked locally: a commit reachable from any
# remote-tracking branch is on the remote.  The previous check GET'd
# https://github.com/<repo>/archive/<sha>.tar.gz to /dev/null, which downloaded
# 88MB to answer a yes/no question, and retried it six times.
git -C .. fetch --quiet origin || true
if [ -z "`git -C .. branch -r --contains ${LRAA_CO} 2>/dev/null`" ]; then
    set +x
    echo "" >&2
    echo "commit ${LRAA_CO} is not on any remote-tracking branch of ${GITHUB_REPO}." >&2
    echo "Images are labelled with this SHA, so it must be pushed for the image to be" >&2
    echo "reproducible by anyone else.  Push it and re-run:" >&2
    echo "" >&2
    echo "    git push origin HEAD" >&2
    echo "" >&2
    exit 1
fi

# A BARE version tag asserts a published release -- that is the whole difference
# between `0.30.0` and `0.30.0-testing`, and someone pulling the bare name has no
# way to tell it was cut mid-development.  This script writes bare version tags and
# the plain `lraa:<version>` alias, so it is a release script and gets the same gate
# as build_docker.latest.sh.  Without it, a devel run silently publishes a version
# that was never released; that happened on 2026-09-01 with 0.30.0 and the tags had
# to be deleted afterwards.
#
# The released commit is derived from `origin/main`, never a version written down
# here, and the test is EQUALITY: every devel branch descends from main, so an
# ancestry test would pass for exactly the commits this rejects.
RELEASE_REF=refs/remotes/origin/main

# FAIL CLOSED on a stale ref, for the same reason as build_docker.latest.sh: the
# reachability check above fetches with `|| true` because it only needs a hint, while
# this gate decides whether a bare version tag gets written.  A local tracking ref
# that has not been updated could name an OLD release, and if HEAD happens to be that
# commit the equality test below passes and republishes superseded code under a
# release name.
#
# EXPLICIT REFSPEC.  `git fetch origin main` is only guaranteed to write FETCH_HEAD;
# whether it also updates refs/remotes/origin/main depends on the configured refspec,
# so a bare `fetch origin main` followed by `rev-parse origin/main` can succeed and
# still read a stale ref.  Naming the destination removes the question.
if ! git -C .. fetch --quiet origin +refs/heads/main:${RELEASE_REF} 2>/dev/null; then
    set +x
    echo "" >&2
    echo "REFUSING to publish release tags: cannot verify the public release." >&2
    echo "" >&2
    echo "Fetching main from origin failed, so ${RELEASE_REF} may be stale and this" >&2
    echo "script cannot tell whether HEAD is the current release.  Restore network" >&2
    echo "access to the remote and re-run." >&2
    echo "" >&2
    exit 1
fi

RELEASE_CO=`git -C .. rev-parse ${RELEASE_REF} 2>/dev/null || echo unknown`
if [ "${LRAA_CO}" != "${RELEASE_CO}" ]; then
    set +x
    echo "" >&2
    echo "REFUSING to publish release tags from a commit that is not the public release." >&2
    echo "" >&2
    echo "  HEAD           ${LRAA_CO}  (VERSION.txt says ${VERSION})" >&2
    echo "  ${RELEASE_REF}    ${RELEASE_CO}" >&2
    echo "" >&2
    echo "This script writes BARE version tags, which assert a published release." >&2
    echo "See the Tags section of Docker/README.md." >&2
    echo "" >&2
    echo "To publish the commit you are on for testing, use a devel tag:" >&2
    echo "" >&2
    echo "    bash build_docker.testing.sh    # writes 'testing' and '<version>-testing'" >&2
    echo "" >&2
    echo "To release: merge to main, push, and re-run this from that commit." >&2
    echo "" >&2
    exit 1
fi

# The GitHub release is the one step only a person takes on purpose, so it is what
# makes a version official.  Equality with main is necessary but not sufficient:
# main was fast-forwarded to an unreleased 0.44.2 on 2026-10-05 precisely to get past
# the check above, and the bare 0.44.2 and :latest tags this script and the former
# build_docker.latest.sh wrote had to be undone.  Images follow the release; they do
# not make one.
#
# Checked against GitHub, not local refs: the release must be published (not a
# draft), its tag must be LRAA_v<VERSION.txt>, and that tag must resolve to HEAD.
RELEASE_TAG=LRAA_v${VERSION}
GH_STATE=`gh release view ${RELEASE_TAG} --repo ${GITHUB_REPO} --json isDraft --jq '.isDraft' 2>/dev/null || echo missing`
TAG_CO=`git -C .. ls-remote origin "refs/tags/${RELEASE_TAG}^{}" "refs/tags/${RELEASE_TAG}" 2>/dev/null | awk 'NR==1 || /\^\{\}$/ {c=$1} END {print c}'`
if [ "${GH_STATE}" != "false" ] || [ "${TAG_CO}" != "${LRAA_CO}" ]; then
    set +x
    echo "" >&2
    echo "REFUSING to publish release tags: ${RELEASE_TAG} is not a published GitHub release of HEAD." >&2
    echo "" >&2
    echo "  HEAD                  ${LRAA_CO}" >&2
    echo "  tag ${RELEASE_TAG}    ${TAG_CO:-<not on origin>}" >&2
    echo "  GitHub release        `[ "${GH_STATE}" = missing ] && echo '<none>' || ([ "${GH_STATE}" = true ] && echo draft || echo published)`" >&2
    echo "" >&2
    echo "If this is NOT an official public release, you want testing images:" >&2
    echo "" >&2
    echo "    bash build_docker.testing.sh" >&2
    echo "" >&2
    echo "If it is, publish the GitHub release for ${RELEASE_TAG} first, then re-run." >&2
    echo "" >&2
    exit 1
fi

# The checkout is staged into the build context by git archive rather than fetched
# from GitHub.  git archive reads content-addressed objects, so the tarball is
# byte-determined by the SHA -- the same guarantee fetching by SHA gave -- without
# the network, and without shipping testing/.  That matters more than it sounds:
# the GitHub archive of this repo is 88MB because it CONTAINS testing/, and every
# Dockerfile downloaded all of it and then ran `rm -rf LRAA/testing` to delete
# ~84MB of it.  Four images plus the old reachability GET made it ~440MB per build
# to install 1.2MB of content, and it put every build at the mercy of an endpoint
# that rate-limits: two builds were lost to a 429 body being written into the
# tarball and surfacing as "gzip: stdin: not in gzip format".
#
# The sidecar .sha is not decoration.  A stale tarball left in the context by an
# interrupted build would otherwise be reused under a new LRAA_CO, producing an
# image whose label names a commit it does not contain.  The Dockerfiles refuse
# unless the two agree.
rm -f lraa_checkout.tar.gz lraa_checkout.sha
git -C .. archive --format=tar.gz --prefix=LRAA/ ${LRAA_CO} \
    `git -C .. ls-tree --name-only ${LRAA_CO} | grep -vx testing` \
    > lraa_checkout.tar.gz
echo ${LRAA_CO} > lraa_checkout.sha
echo "staged checkout `du -h lraa_checkout.tar.gz | cut -f1` for ${LRAA_CO} (testing/ excluded)"

REGISTRY=us-central1-docker.pkg.dev/methods-dev-lab/lraa


#docker buildx create --name terra-builder --use

#docker buildx build --platform linux/amd64 \
#  -t us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-core:${VERSION} \
#  --push .


# lraa-base carries the dependencies the three published images share and is not
# pushed; its layers ship inside them.  It is built first because they are all
# FROM it.
#
#   image           dockerfile
#   lraa-base       Dockerfile.base      (pulled; build_docker.deps.sh)
#   lraa-sc-base    Dockerfile.sc-base   (pulled; build_docker.deps.sh)
#   lraa-core       Dockerfile.core
#   lraa-sc         Dockerfile.sc
#   lraa-orf        Dockerfile.orf
#
# Every image takes the LRAA checkout as its final layer, from the commit named
# by the LRAA_CO build arg, so bumping a version rebuilds one small layer rather
# than recompiling Seurat.  Passing it as a build arg keeps one copy of the SHA
# instead of four Dockerfiles that can drift apart.
#
# ${VERSION} and :latest are written from this one build, so the two release
# pointers cannot name different code.  :testing belongs to build_docker.testing.sh
# and means "built from the commit under test": a release build stamping it too
# would leave the WDL tests pointed at released code, which is the one thing
# they must not be.

# The dependency images are PULLED, never rebuilt here.  They hold no LRAA code,
# so a release cannot change them, and rebuilding lraa-base gave it a new image
# id that invalidated every layer below FROM in Dockerfile.sc -- 3583 s of
# recompiling Seurat on the v0.34.0 build.  build_docker.deps.sh owns them.
#
# The dated set named in DEPS_TAG.txt, so a commit builds against the dependency
# set it was tested with. Dependency images have no :latest in use: that tag is
# reserved for official releases and build_docker.deps.sh does not write it.
# Override with LRAA_DEPS_TAG=<YYYYMMDD> to try another set.
LRAA_DEPS_TAG=${LRAA_DEPS_TAG:-`cat DEPS_TAG.txt`}
BASE_IMAGE=${REGISTRY}/lraa-base:${LRAA_DEPS_TAG}
SC_BASE_IMAGE=${REGISTRY}/lraa-sc-base:${LRAA_DEPS_TAG}

docker pull ${BASE_IMAGE}
docker pull ${SC_BASE_IMAGE}

build_image() {
    local name=$1
    local dockerfile=$2

    docker build -f ${dockerfile} \
        --build-arg LRAA_BASE_IMAGE=${BASE_IMAGE} \
        --build-arg LRAA_SC_BASE_IMAGE=${SC_BASE_IMAGE} \
        --build-arg LRAA_VERSION=v${VERSION} \
        --build-arg LRAA_CO=${LRAA_CO} \
        -t ${REGISTRY}/${name}:${VERSION} .
}

# 'lraa' is an alias for 'lraa-core', not a separate build.  Every pull off the
# plain name costs us egress, so the plain name has to be the smallest image
# that can run an assembly, not the one carrying R and the ORF tools.
alias_core() {
    local tag=$1

    docker tag ${REGISTRY}/lraa-core:${VERSION} ${REGISTRY}/lraa:${tag}
    docker push ${REGISTRY}/lraa:${tag}
}

# Every image is built and stamped-checked before ANY of them is pushed.  Pushing
# inside the build loop publishes each as it completes, so a check failing on the
# last one leaves the registry holding a partial set: some tags on this commit,
# some on the previous, nothing recording which.  For release tags that is worse
# than for testing tags, because :latest is what every WDL default resolves to.
IMAGES="lraa-core lraa-sc lraa-orf"

build_image lraa-core     Dockerfile.core
build_image lraa-sc       Dockerfile.sc
build_image lraa-orf      Dockerfile.orf

# Each image separately: they share a base and a build arg, but nothing
# structurally forces the checkout to match, which is how four images drifted
# apart before.
for name in ${IMAGES}; do
    STAMPED=`docker inspect ${REGISTRY}/${name}:${VERSION} \
        --format '{{index .Config.Labels "org.opencontainers.image.revision"}}'`
    if [ "${STAMPED}" != "${LRAA_CO}" ]; then
        set +x
        echo "" >&2
        echo "${name}:${VERSION} is stamped ${STAMPED}, expected ${LRAA_CO}." >&2
        echo "Nothing has been pushed.  A stale cached layer is the usual cause." >&2
        exit 1
    fi
done

# The version too, and also before the push: an image can build and run while
# carrying the wrong checkout, and the reported version is compiled into that
# checkout.  Printing it after publication tells you what you already shipped.
EXPECTED="LRAA VERSION: v${VERSION}"
REPORTED=`docker run --rm ${REGISTRY}/lraa-core:${VERSION} /usr/local/src/LRAA/LRAA --version`
if [ "${REPORTED}" != "${EXPECTED}" ]; then
    set +x
    echo "" >&2
    echo "lraa-core:${VERSION} reports '${REPORTED}', expected '${EXPECTED}'." >&2
    echo "Built from ${LRAA_CO}.  Nothing has been pushed." >&2
    exit 1
fi
echo "lraa-core:${VERSION} reports ${REPORTED}, built from ${LRAA_CO}"

for name in ${IMAGES}; do
    docker push ${REGISTRY}/${name}:${VERSION}
done

alias_core ${VERSION}

for name in ${IMAGES}; do
    docker tag ${REGISTRY}/${name}:${VERSION} ${REGISTRY}/${name}:latest
    docker push ${REGISTRY}/${name}:latest
done

alias_core latest

