#!/bin/bash
set -euo pipefail
umask 077
ulimit -c 0
set -C
stage=$PWD
root=${stage%/*}
batch=$1
lock=$2
begin=$3
shift 3
[[ $batch == "${stage##*/}" && ${root##*/} =~ ^mintx-phase1-[a-f0-9]{24}$ && $begin =~ ^[0-3]$ ]]
tag=
if ((begin)); then tag=.$begin; fi
record_exit() { echo "$?" > "$stage/exit$tag"; }
trap record_exit EXIT
[[ $QUEUE == mjobs.q && $NSLOTS == 4 && $NHOSTS == 1 && $JOB_ID =~ ^[0-9]+$ ]]
[[ $lock =~ ^[a-f0-9]{64}$ && $(stat -f -c %T "${TMPDIR:?}") == xfs ]]
export LC_ALL=C
export GOMAXPROCS=2
panel="$HOME/benchmark_work/mintx-panel-20261222.57ymyxGT"
cache="$HOME/benchmark_work/mintx-spectrum-20261224.KnlAVfZ7"
assets=$panel/source_data/assets
work=$(mktemp -d "$TMPDIR/phase1.XXXXXXXX")
cd "$work"
export TMPDIR="$work/tmp"
mkdir tmp project bench bench/tmp bench/result localhome cache
cp "$root/code.tgz" .
echo "$lock  code.tgz" | sha256sum -c -
tar -xzf code.tgz -C project
(cd project && sha256sum -c --quiet files.sha)
# Login and compute nodes have different system Python defaults.
NODE_PYTHON=$(command -v python3.12 || command -v python3)
export NODE_PYTHON
"$NODE_PYTHON" -BS -c 'import sys; sys.exit(sys.version_info < (3,11))'
store="$work/project/bench"
unit=$batch
# One result at a time. The next trial cannot start before a verified cleanup.
handoff() {
    "$NODE_PYTHON" -BS "$store/phase1_pack.py" "$stage" "$lock" "$unit"
    for ((tick=0; tick<180; tick++)); do
        if [[ -s "$stage/$unit.ack" && ! -e "$stage/$unit.zip" ]]; then
            "$NODE_PYTHON" -BS "$store/phase1_pack.py" "$stage" "$lock" "$unit" check
            return
        fi
        sleep 10
    done
    # No next trial can run after a lost ACK. A terminal unit remains transferable.
    if [[ $unit != "$batch" && $unit != "$batch.3" ]]; then
        return 75
    fi
}
fail_stage() {
    local code=$?
    trap - ERR
    if [[ ! -e $stage/$unit.ready && ! -e $stage/$unit.zip ]]; then
        printf '{"status":"infra_failed","returncode":%d}\n' "$code" > "$work/bench/result/error.json"
        if [[ ! -e $work/bench/result/report.json ]]; then
            cp "$work/bench/result/error.json" "$work/bench/result/report.json"
        fi
        handoff
    fi
    exit "$code"
}
trap fail_stage ERR
if [[ $batch == probe ]]; then
    printf '{"status":"ok","probe":"%s"}\n' "$lock" > bench/result/report.json
    handoff
    exit 0
fi
if [[ $batch == build ]]; then
    bash "$store/phase1_build.sh" "$assets" "$cache" > bench/result/build.log 2>&1
    hash=$(sha256sum bench/result/mintx)
    printf '{"status":"ok","mintx":"%s"}\n' "${hash%% *}" > bench/result/report.json
    cat bench/result/mintx > "$root/mintx"
    chmod 700 "$root/mintx"
    handoff
    exit 0
fi
binary=$1
if [[ $batch == qc-* ]]; then
    run=${batch#qc-}
else
    run=${batch%%-*}
    tool=${batch#*-}
    unit=$batch.$begin
fi
# The scheduler TMPDIR, image, executable, refs, tools, HOME and caches are node-local.
if [[ $batch != qc-* && ${3:-} != first ]]; then
    "$NODE_PYTHON" -BS "$store/phase1_pack.py" cpu "$3"
fi
[[ $(df -B1 --output=avail . | awk 'NR==2{print $1}') -gt 80000000000 ]]
rsync -L --bwlimit=20480 "$HOME/genegalleon/genegalleon.sif" image.sif
echo '9d0ab4221e9a3c1ddeae072f30c983a0a99858e56b9fd250cd73a02ec0e07037  image.sif' | sha256sum -c -
rsync -aL --bwlimit=20480 "$assets/bin/tl" bench/
cp "$root/mintx" bench/mintx
echo "$binary  bench/mintx" | sha256sum -c -
(cd bench && "$NODE_PYTHON" -BS "$store/phase1_worker.py" stage "$run" "$panel" "$stage")
set +u
modules=/etc/profile.d/modules.sh
# shellcheck source=/dev/null
source "$modules"
module use /usr/local/package/modulefiles
module load apptainer
set -u
export APPTAINER_CACHEDIR="$work/cache" APPTAINER_TMPDIR="$work/tmp"
export APPTAINERENV_TMPDIR=/bench/tmp APPTAINERENV_LC_ALL=C APPTAINERENV_OMP_NUM_THREADS=4
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1 APPTAINERENV_NUMEXPR_NUM_THREADS=1
export APPTAINERENV_JAVA_TOOL_OPTIONS="-Xmx8g -Xms8m -XX:ActiveProcessorCount=4 -XX:MaxDirectMemorySize=6g"
inside() {
    apptainer exec --cleanenv --containall --no-mount hostfs,bind-paths \
        --home "$work/localhome:/localhome" -B "$work/bench:/bench,$work/project:/project:ro" \
        --pwd /bench image.sif python3 -BSu /project/bench/phase1_worker.py "$@"
}
if [[ $batch == qc-* ]]; then
    inside prepare "$run" > bench/result/prepare.log 2>&1
    # A private dependency, like the built binary. Match its archived hash
    # before each block so all methods use one Salmon selection per run.
    if [[ -f bench/result/eligible.json && -d bench/quant ]]; then
        cat bench/result/eligible.json > "$stage/eligible.json"
    fi
    handoff
else
    inside prepare "$run" "$2" > bench/result/prepare.log 2>&1
    for ((trial=begin; trial<=3; trial++)); do
        unit=$batch.$trial
        inside trial "$run" "$tool" "$trial" > bench/result/trial.log 2>&1
        handoff
        mv bench/result "bench/finished-$trial"
        mkdir bench/result
    done
fi
