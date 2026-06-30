#!/usr/bin/env bash
set -euo pipefail

image="${MINTX_TRANSLIG_IMAGE:-mintx-translig:1.3}"
engine="${MINTX_CONTAINER_ENGINE:-}"
if [[ -z "$engine" ]]; then
  if command -v docker >/dev/null 2>&1; then
    engine=docker
  elif command -v podman >/dev/null 2>&1; then
    engine=podman
  else
    echo "run_translig_container.sh: set MINTX_CONTAINER_ENGINE or install docker/podman" >&2
    exit 127
  fi
fi

root="$(pwd -P)"

map_path() {
  local value="$1"
  local abs
  if [[ "$value" = /* ]]; then
    abs="$value"
  else
    abs="$root/$value"
  fi
  abs="$(python3 - "$abs" <<'PY'
import os
import sys
print(os.path.abspath(sys.argv[1]))
PY
)"
  case "$abs" in
    "$root") printf '/work' ;;
    "$root"/*) printf '/work/%s' "${abs#"$root"/}" ;;
    *)
      echo "run_translig_container.sh: path is outside current working directory: $value" >&2
      exit 2
      ;;
  esac
}

mapped=()
while [[ "$#" -gt 0 ]]; do
  case "$1" in
    -l|-r|-u|-o)
      flag="$1"
      shift
      if [[ "$#" -eq 0 ]]; then
        echo "run_translig_container.sh: missing value for $flag" >&2
        exit 2
      fi
      mapped+=("$flag" "$(map_path "$1")")
      ;;
    *)
      mapped+=("$1")
      ;;
  esac
  shift
done

exec "$engine" run --rm \
  -u "$(id -u):$(id -g)" \
  -v "$root:/work" \
  -w /work \
  "$image" \
  "${mapped[@]}"
