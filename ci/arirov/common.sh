# ci/arirov/common.sh: what ci/arirov's scripts share. Sourced, not run.
#
#   arirov_repo                  this repository's root
#   arirov_min_libcvc            share/arirov/main.ari's meta.min_libcvc (4.0.16)
#   arirov_lock_version LOCK PKG a cvcpkg lockfile's version of PKG, without +cvc.N (4.0.16)
#   arirov_at_least HAVE WANT    true when version HAVE >= WANT
#   arirov_setenv NAME=VALUE...  for the job's later steps ($GITHUB_ENV), else printed as exports
#   arirov_output NAME=VALUE     a step output ($GITHUB_OUTPUT), else printed

arirov_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)

arirov_min_libcvc() {
  sed -n 's/^[[:space:]]*min_libcvc:[[:space:]]*\([0-9.]*\).*/\1/p' "$arirov_repo/share/arirov/main.ari"
}

arirov_lock_version() {
  local v
  v=$(sed -n "/^- name: $2\$/{n;s/^[[:space:]]*version:[[:space:]]*//p;}" "$1" | tr -d "\"'")
  printf '%s\n' "${v%%+*}"
}

arirov_at_least() {
  [ "$(printf '%s\n%s\n' "$2" "$1" | sort -V | head -1)" = "$2" ]
}

arirov_setenv() {
  if [[ -n "${GITHUB_ENV:-}" ]]; then
    printf '%s\n' "$@" >>"$GITHUB_ENV"
  else
    printf 'export %q\n' "$@"
  fi
}

arirov_output() {
  if [[ -n "${GITHUB_OUTPUT:-}" ]]; then
    printf '%s\n' "$1" >>"$GITHUB_OUTPUT"
  else
    printf 'output: %s\n' "$1"
  fi
}
