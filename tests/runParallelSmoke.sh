#!/bin/bash
# Bounded two-rank I/O/transport smoke; not physical validation or scaling data.
set -eo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
: "${WM_PROJECT_DIR:?Source the OpenFOAM v2506 environment first}"
. "$WM_PROJECT_DIR/etc/bashrc"
set -eu
mkdir -p "$root/tests/profile_output"
out=$(mktemp -d "$root/tests/profile_output/parallel-smoke-XXXXXX")
printf 'Parallel smoke output: %s\n' "$out"
mpi=(mpirun --oversubscribe --timeout 90 -np 2)
if [ "$(uname -s)" = Darwin ]; then
    export PMIX_MCA_ptl_tcp_if_include="${GSIS_MPI_IFACE:-en0}"
    mpi+=(--mca prte_if_include "${GSIS_MPI_IFACE:-en0}")
fi

record_run() {
    local label=$1 logfile=$2 status=0
    shift 2
    "$@" > "$logfile" 2>&1 || status=$?
    printf '%s exit=%s log=%s\n' "$label" "$status" "$logfile" | tee -a "$out/results.txt"
    return "$status"
}

copy_case() {
    local source=$1 target=$2
    mkdir -p "$target/0" "$target/constant" "$target/system"
    rsync -a --exclude=lagrangian --exclude=uniform "$source/0/" "$target/0/"
    rsync -a --exclude=polyMesh "$source/constant/" "$target/constant/"
    rsync -a "$source/system/" "$target/system/"
    cp "$root/tests/parallelSmokeDecomposeParDict" "$target/system/decomposeParDict"
}

copy_case "$root/solver/tutorials/dvmKineticWall" "$out/dvm"
(
    cd "$out/dvm"
    foamDictionary system/controlDict -entry endTime -set 0.001 > log.configure
    foamDictionary constant/DVMProperties -entry writeDistributions -set true >> log.configure
    foamDictionary constant/DVMProperties -entry profileTimings -set true >> log.configure
    foamDictionary constant/GSISProperties -entry GSIS.maxOuterIter -set 2 >> log.configure
    foamDictionary constant/GSISProperties -entry GSIS.macroMaxIter -set 5 >> log.configure
    foamDictionary constant/GSISProperties -entry GSIS.outerRequireConvergence -set false >> log.configure
    foamDictionary constant/GSISProperties -entry GSIS.macroRequireConvergence -set false >> log.configure
    record_run dvm.mesh "$PWD/log.blockMesh" blockMesh
    record_run dvm.decompose "$PWD/log.decomposePar" decomposePar
    if record_run dvm.parallel "$PWD/log.solver" "${mpi[@]}" "$FOAM_USER_APPBIN/GSISFOAM" -parallel; then
        if record_run dvm.reconstruct "$PWD/log.reconstructPar" reconstructPar -latestTime; then
            foamDictionary system/controlDict -entry startFrom -set latestTime >> log.configure
            foamDictionary system/controlDict -entry endTime -set 0.002 >> log.configure
            record_run dvm.serialRestart "$PWD/log.restart" "$FOAM_USER_APPBIN/GSISFOAM" || true
            record_run dvm.parallelRestart "$PWD/log.parallelRestart" "${mpi[@]}" "$FOAM_USER_APPBIN/GSISFOAM" -parallel || true
        fi
    fi
)

copy_case "$root/solver/tutorials/digCavity" "$out/initial"
(
    cd "$out/initial"
    foamDictionary constant/dsmcProperties -entry BinaryCollisionModel -set VariableHardSphere > log.configure
    foamDictionary system/controlDict -entry deltaT -set 2e-5 >> log.configure
    foamDictionary system/controlDict -entry endTime -set 8e-5 >> log.configure
    foamDictionary system/controlDict -entry writeInterval -set 4 >> log.configure
    foamDictionary constant/DIGProperties -entry warmupSteps -set 2 >> log.configure
    foamDictionary constant/DIGProperties -entry couplingInterval -set 2 >> log.configure
    foamDictionary constant/DIGProperties -entry macroIterations -set 10 >> log.configure
    record_run dsmc.mesh "$PWD/log.blockMesh" blockMesh
    record_run dsmc.initialise "$PWD/log.initialise" "$FOAM_USER_APPBIN/dsmcInitialiseOptimized"
)
for variant in optimized optimizedNative optimizedSubcycled openfoamDsmc; do
    mkdir -p "$out/$variant"
    rsync -a "$out/initial/0" "$out/initial/constant" "$out/initial/system" "$out/$variant/"
    (
        cd "$out/$variant"
        solver="$FOAM_USER_APPBIN/dsmcFoamOptimized"
        if [ "$variant" != optimized ]; then
            solver="$FOAM_USER_APPBIN/GSISFOAM"
            foamDictionary constant/dsmcProperties -entry BinaryCollisionModel -set DIGBinaryCollision > log.configure
            foamDictionary constant/DIGProperties -entry dsmcTransportMode -set "$variant" >> log.configure
            foamDictionary constant/DIGProperties -entry dsmcSubcycles -set 4 >> log.configure
            foamDictionary constant/DIGProperties -entry maxParticleCourant -set 1e6 >> log.configure
            foamDictionary constant/DIGProperties -entry maxCollisionTimeRatio -set 1e6 >> log.configure
        else
            # The observer is registered in GSISFOAM, not the standalone benchmark.
            foamDictionary constant/dsmcProperties -entry WallInteractionModel -set MaxwellianThermal >> log.configure
        fi
        record_run "$variant.decompose" "$PWD/log.decomposePar" decomposePar
        if record_run "$variant.parallel" "$PWD/log.solver" "${mpi[@]}" "$solver" -parallel; then
            foamDictionary system/controlDict -entry startFrom -set latestTime >> log.configure
            foamDictionary system/controlDict -entry endTime -set 0.0001 >> log.configure
            if record_run "$variant.reconstruct" "$PWD/log.reconstructPar" reconstructPar -latestTime; then
                record_run "$variant.serialRestart" "$PWD/log.restart" "$solver" || true
            fi
            # Also exercise direct restart from the saved per-processor state.
            record_run "$variant.parallelRestart" "$PWD/log.parallelRestart" "${mpi[@]}" "$solver" -parallel || true
        fi
    )
done
printf 'Finished bounded parallel smoke: %s\n' "$out"
if rg -q ' exit=[1-9][0-9]* ' "$out/results.txt"; then
    echo 'One or more checks failed; see results.txt and the referenced logs.' >&2
    exit 1
fi
