#!/usr/bin/env bash

# Exit immediately if any command fails
set -e

# Default value for NoSC_f if not provided by the user
NoSC_f="0"
WORKSPACE="workspace.root"
FREEZE=""
EXTRA_SET=""
EXTRA_ARGS=""
RANGES=""

# Print usage instructions
usage() {
    echo "Usage: $0 [-f|--nosc-f VALUE] [-w|--workspace PATH] [-z|--freeze P1,P2] [-S|--set K=V,...] [-x|--extra \"ARGS\"] [-R|--ranges P=lo,hi:...]"
    echo "  -f, --nosc-f     Set the NoSC_f value for the first command (Default: 0)"
    echo "  -w, --workspace  Path to the workspace root file (Default: workspace.root)"
    echo "  -z, --freeze     Comma-separated parameters frozen at 0 in every fit, e.g. NoSC_f_SB for option (a) (Default: none)"
    echo "  -S, --set        Extra --setParameters entries, e.g. mask_UL18_muon_SR=0 (Default: none)"
    echo "  -x, --extra      Extra combine arguments, e.g. \"--snapshotName MultiDimFit --toysFrequentist --bypassFrequentistFit\""
    echo "  -R, --ranges     --setParameterRanges entries, e.g. NoSC_f=-4,4:NoSC_f_SB=-4,4 (shapeU parameters start at [-1,1]) (Default: none)"
    exit 1
}

# Parse command line optional arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -f|--nosc-f)
            NoSC_f="$2"
            shift 2
            ;;
        -w|--workspace)
            WORKSPACE="$2"
            shift 2
            ;;
        -z|--freeze)
            FREEZE="$2"
            shift 2
            ;;
        -S|--set)
            EXTRA_SET="$2"
            shift 2
            ;;
        -R|--ranges)
            RANGES="$2"
            shift 2
            ;;
        -x|--extra)
            EXTRA_ARGS="$2"
            shift 2
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown option: $1"
            usage
            ;;
    esac
done

# Ensure the workspace file actually exists
if [ ! -f "${WORKSPACE}" ]; then
    echo "Error: Workspace file '${WORKSPACE}' not found!"
    exit 1
fi

# Parameters for every fit: r frozen at 1, NoSC_f at the Asimov/injected value, the --freeze list frozen at 0,
# plus the extra --setParameters entries (e.g. unmasking the SR in realistic-expected mode)
FREEZE_LIST="r${FREEZE:+,${FREEZE}}"
FREEZE_SET=""
for p in ${FREEZE//,/ }; do FREEZE_SET="${FREEZE_SET},${p}=0"; done
set_params() { echo "r=1,NoSC_f=$1${FREEZE_SET}${EXTRA_SET:+,${EXTRA_SET}}"; }
# --setParameterRanges for every fit (shapeU parameters are created with range [-1, 1]); OTHER_RANGES drops NoSC_f
range_args() { [ -n "$1" ] && echo "--setParameterRanges $1"; }
OTHER_RANGES=$(echo "${RANGES}" | tr ':' '\n' | grep -v '^NoSC_f=' | paste -sd: -)
# frozen parameters are not free in the fit: keep them out of the per-nuisance fits and of the plot
EXCLUDE="r${FREEZE:+,${FREEZE}}"

# Print input parameters
echo ""
echo "Target Workspace: ${WORKSPACE}"
echo "NoSC_f value for the fit: ${NoSC_f}"
echo "Frozen parameters: ${FREEZE_LIST}   extra settings: ${EXTRA_SET:-none}   extra args: ${EXTRA_ARGS:-none}"
echo ""


# -----------------------------------------------------------------------------
# Initial fit, every nuisance parameter floats

OUTNAME="Impacts_NoSC_f_${NoSC_f}"

echo "-------------------------------------------------------------------------"
echo "Running global fit for Impacts"
echo "Setting NoSC_f = ${NoSC_f}"
echo ""

combineTool.py -M Impacts -d ${WORKSPACE} -m 120\
    -t -1 \
    --doInitialFit --robustFit 1 \
    --redefineSignalPOIs NoSC_f \
    --setParameters $(set_params ${NoSC_f}) \
    --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} $(range_args "${RANGES}") \
    -n ${OUTNAME}

echo ""

# -----------------------------------------------------------------------------
# Individual nuisance fits

echo "-------------------------------------------------------------------------"
echo "Running individual nuisance fits for Impacts"
echo "Setting NoSC_f = ${NoSC_f}"
echo ""

combineTool.py -M Impacts -d ${WORKSPACE} -m 120\
    -t -1 \
    --doFits --robustFit 1 \
    --redefineSignalPOIs NoSC_f \
    --setParameters $(set_params ${NoSC_f}) \
    --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} $(range_args "${RANGES}") \
    --exclude ${EXCLUDE} \
    -n ${OUTNAME}

echo ""

# -----------------------------------------------------------------------------
# Collect the results

echo "-------------------------------------------------------------------------"
echo "Collecting results from previous fits into ${OUTNAME}.json for Impacts plot"
echo ""

combineTool.py -M Impacts -d ${WORKSPACE} -m 120\
    --redefineSignalPOIs NoSC_f \
    --setParameters $(set_params ${NoSC_f}) \
    --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} $(range_args "${RANGES}") \
    --exclude ${EXCLUDE} \
    -o ${OUTNAME}.json \
    -n ${OUTNAME}

echo ""


# -----------------------------------------------------------------------------
# Plot the results

echo "-------------------------------------------------------------------------"
echo "Making Impacts plot"
echo ""

plotImpacts.py -i ${OUTNAME}.json -o Impacts_NoSC_f_${NoSC_f}

echo ""