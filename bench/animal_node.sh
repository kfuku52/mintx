#!/bin/bash
# One SGE array task per dataset. Only bench/evidence leaves private scratch.
# Default 5M job
#   animal_node.sh CODE_SHA256 /path/to/frozen-mintx /path/to/tl /path/to/image.sif
# Separate 1M job with MinTx 0.7.2 assembly and selection at both depths
#   animal_node.sh CODE_SHA256 /path/to/frozen-mintx /path/to/tl /path/to/image.sif nested /path/to/mintx-0.7.2 MINTX_SHA256
set -Eeuo pipefail
umask 077
ulimit -c 0
set -C
export LC_ALL=C GOMAXPROCS=2

stage=$PWD
launcher=$0
[[ $launcher == /* ]] || launcher=$stage/$launcher
# Bash 3.2 can continue after a failed [[ ... ]] even with errexit.
[[ ${JOB_ID:?} =~ ^[0-9]+$ ]] || exit 2
case ${SGE_TASK_ID:?} in
    1) run=DRR351377;   acc=GCF_000001215.4 ;;
    2) run=SRR2029856;  acc=GCF_052040795.2 ;;
    3) run=SRR32903297; acc=GCF_000001635.27 ;;
    *) exit 2 ;;
esac
[[ ${TMPDIR:?} == /* && $(stat -f -c %T "$TMPDIR") == xfs ]] || exit 2
work=$(mktemp -d "$TMPDIR/animal.XXXXXXXX")
cd "$work"
export TMPDIR="$work/tmp"
mkdir -p bench/evidence
archive="$stage/animal-$run-$SGE_TASK_ID-$JOB_ID.tar.gz"
phase=bootstrap
line=0

pack() {
    local partial status=0
    printf '{"run":"%s","task":%s,"job_id":"%s","phase":"%s","line":%d,"exit":%d}\n' \
        "$run" "$SGE_TASK_ID" "$JOB_ID" "$phase" "$line" "$1" > bench/evidence/node.json
    tar -czf result.tar.gz -C bench/evidence .
    tar -tzf result.tar.gz > /dev/null
    # Publish only a complete file. A competing job cannot replace it.
    [[ ! -e $archive && ! -L $archive ]] || return 1
    partial=$(mktemp "$stage/.animal-$JOB_ID-$SGE_TASK_ID.XXXXXXXX")
    rsync -L --bwlimit=20480 result.tar.gz "$partial" || status=$?
    if ((status == 0)); then ln "$partial" "$archive" || status=$?; fi
    rm -f -- "$partial"
    return "$status"
}

finish() {
    local code=$1 packed
    trap - ERR EXIT HUP INT TERM
    set +e
    (set -e; pack "$code")
    packed=$?
    if ((packed)); then
        echo "could not save $archive (archive exit $packed)" >&2
        if ((code == 0)); then code=$packed; fi
    fi
    printf 'run=%s task=%s job=%s phase=%s exit=%d\n' "$run" "$SGE_TASK_ID" "$JOB_ID" "$phase" "$code"
    exit "$code"
}
# Bash can run EXIT while main's redirection is still active. Keep archive
# errors visible to the scheduler even when the worker itself also failed.
exec 3>&1 4>&2
trap 'line=$LINENO' ERR
trap 'finish "$?" >&3 2>&4' EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

inside() {
    ulimit -s 8192
    set -- "$1" "$SGE_TASK_ID" "$run" "$acc" "$JOB_ID" "$code_sha"
    if [[ -n $current_sha ]]; then set -- "$@" nested "$current_sha"; fi
    # Clear inherited site binds as well as excluding hostfs and configured binds.
    env -i PATH="$PATH" HOME="$work/localhome" TMPDIR="$work/tmp" LC_ALL=C GOMAXPROCS=2 \
        APPTAINER_CACHEDIR="$work/cache" APPTAINER_TMPDIR="$work/tmp" \
        APPTAINERENV_TMPDIR=/bench/tmp APPTAINERENV_LC_ALL=C APPTAINERENV_OMP_NUM_THREADS=4 \
        APPTAINERENV_OMP_STACKSIZE=4M \
        APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1 APPTAINERENV_NUMEXPR_NUM_THREADS=1 \
        APPTAINERENV_JAVA_TOOL_OPTIONS="-Xmx8g -Xms8m -XX:ActiveProcessorCount=4 -XX:MaxDirectMemorySize=6g" \
        apptainer exec --cleanenv --containall --no-mount hostfs,bind-paths \
        --home "$work/localhome:/localhome" -B "$work/bench:/bench,$work/project:/project:ro" \
        --pwd /bench image.sif python3 -BSu /project/bench/animal_extension.py "$@" 3>&- 4>&-
}

main() {
    [[ $# == 4 || $# == 7 ]] || return 2
    [[ $1 =~ ^[a-f0-9]{64}$ && $2 == /* && $3 == /* && $4 == /* ]] || return 2
    if [[ $# == 7 ]]; then
        [[ $5 == nested && $6 == /* && $7 =~ ^[a-f0-9]{64}$ ]] || return 2
    fi
    local code_sha=$1 mintx=$2 tl=$3 image=$4 current=${6-} current_sha=${7-}
    [[ $QUEUE == mjobs.q && $NSLOTS == 4 && $NHOSTS == 1 ]] || return 1
    [[ ! -e $archive && ! -L $archive ]] || return 1
    [[ $(df -B1 --output=avail . | awk 'NR==2{print $1}') -gt 80000000000 ]] || return 1
    mkdir tmp project bench/tmp localhome cache
    phase=code
    rsync -L --bwlimit=20480 "$stage/code.tgz" code.tgz
    echo "$code_sha  code.tgz" | sha256sum -c -
    tar -xzf code.tgz -C project
    cmp "$launcher" project/bench/animal_node.sh
    cmp "$stage/panel.json" project/panel.json

    phase=modules
    set +u
    # shellcheck source=/dev/null
    source /etc/profile.d/modules.sh
    module use /usr/local/package/modulefiles
    module load apptainer
    set -u
    apptainer --version
    phase=assets
    rsync -L --bwlimit=20480 "$image" image.sif
    echo '9d0ab4221e9a3c1ddeae072f30c983a0a99858e56b9fd250cd73a02ec0e07037  image.sif' | sha256sum -c -
    rsync -aL --bwlimit=20480 "$tl/" bench/tl/
    rsync -L --bwlimit=20480 "$mintx" bench/mintx
    echo 'a276e85ec2ba447bfd96a4bb7fd516b2b7e86e4629ea0af9f48ec4a779f959ff  bench/mintx' | sha256sum -c -
    chmod 700 bench/mintx
    if [[ -n $current_sha ]]; then
        phase=current
        rsync -L --bwlimit=20480 "$current" bench/mintx-current
        echo "$current_sha  bench/mintx-current" | sha256sum -c -
        chmod 700 bench/mintx-current
    fi

    phase=isolation
    inside isolation
    phase=stage
    local refs=$stage/refs/$acc
    rsync -L --bwlimit=20480 "$stage/data/${run}_"{1,2}.fastq.gz bench/
    rsync -L --bwlimit=20480 "$refs/"{reference.json,assembly_report.txt,genomic.gff.gz,genomic.fna.gz,rna.fna.gz} bench/
    phase=benchmark
    inside run
    phase=complete
}
main "$@" > bench/evidence/node.log 2>&1
