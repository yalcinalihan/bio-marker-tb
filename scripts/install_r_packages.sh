#!/usr/bin/env bash
# Run only after activating the Conda environment from environment.yml.
set -euo pipefail
: "${CONDA_PREFIX:?Activate the benchmark Conda environment first.}"
if [[ "$(command -v R)" != "$CONDA_PREFIX/bin/R" ]]; then
  echo "R must resolve to the active Conda environment" >&2; exit 1
fi
export R_LIBS_USER="$CONDA_PREFIX/lib/R/library"
export MAKEFLAGS="${MAKEFLAGS:--j2}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fetch() {
  local name="$1" sha="$2"; shift 2
  local url
  for url in "$@"; do
    if curl --fail --location --silent --show-error --retry 2 --max-time 180 "$url" -o "$work/$name"; then
      if printf '%s  %s\n' "$sha" "$work/$name" | sha256sum -c -; then
        return 0
      fi
      echo "Checksum mismatch; refusing to install $name" >&2
      return 1
    fi
  done
  echo "Unable to retrieve $name from its official source" >&2
  return 1
}
fetch statmod_1.5.3.tar.gz 238c29536e2b060c888752d794c67ab71e735f779abff1e76f3f00e9d5354b7c \
  https://cran.r-project.org/src/contrib/statmod_1.5.3.tar.gz \
  https://cran.r-project.org/src/contrib/Archive/statmod/statmod_1.5.3.tar.gz
fetch limma_4.0.1.tar.gz 22397627dd09f687e202e01b5d90c7d409f2a5345ec73509107cb3eaa66b46c4 \
  https://bioconductor.org/packages/3.24/bioc/src/contrib/limma_4.0.1.tar.gz \
  https://bioconductor.org/packages/3.24/bioc/src/contrib/Archive/limma/limma_4.0.1.tar.gz
fetch glmnet_5.2.tar.gz 5a3e4ce2ca463484e78c484a2cc4a7db8d079bc980f91aaae647694d3adb4fdf \
  https://cran.r-project.org/src/contrib/glmnet_5.2.tar.gz \
  https://cran.r-project.org/src/contrib/Archive/glmnet/glmnet_5.2.tar.gz
for package in statmod_1.5.3 limma_4.0.1 glmnet_5.2; do
  R CMD INSTALL --library="$R_LIBS_USER" "$work/$package.tar.gz"
done
Rscript --vanilla -e 'stopifnot(getRversion() == "4.6.2", packageVersion("glmnet") == "5.2", packageVersion("limma") == "4.0.1", packageVersion("statmod") == "1.5.3"); for(p in c("glmnet","limma","statmod")) { library(p,character.only=TRUE); cat(p,as.character(packageVersion(p)),"\n") }'
