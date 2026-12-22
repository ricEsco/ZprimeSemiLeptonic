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

# Print input parameters
echo ""
echo "Target Workspace: ${WORKSPACE}"
echo "NoSC_f value for the scan: ${NoSC_f}"
echo "Frozen parameters: ${FREEZE_LIST}   extra settings: ${EXTRA_SET:-none}   extra args: ${EXTRA_ARGS:-none}"

# -----------------------------------------------------------------------------
# Grid scan for expected sensitivity 
SCAN_POINTS="500"
NOSC_F_MIN="-1.0"
NOSC_F_MAX="1.5"
SENSITIVITY_OUTNAME=".ExpectedSensitivityScan_NoSC_f_${NoSC_f}"

echo "-------------------------------------------------------------------------"
echo "Sensitivity Scan using --algo grid"
echo "Setting NoSC_f = ${NoSC_f}"
echo "Scanning NoSC_f from ${NOSC_F_MIN} to ${NOSC_F_MAX} over ${SCAN_POINTS} points"
echo ""

combine -M MultiDimFit ${WORKSPACE} \
    -t -1 \
    --redefineSignalPOIs NoSC_f \
    --setParameters $(set_params ${NoSC_f}) \
    --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} \
    --algo grid --points ${SCAN_POINTS} --setParameterRanges NoSC_f=${NOSC_F_MIN},${NOSC_F_MAX}${OTHER_RANGES:+:${OTHER_RANGES}} \
    -n ${SENSITIVITY_OUTNAME}

echo ""

# -----------------------------------------------------------------------------
# Fixed point significance evaluation (from NoSC to SM point)
NoSC_POINT="1.0"
SIGNIFICANCE_OUTNAME=".ExpectedSignificance_fixedPoint_NoSC_f_${NoSC_POINT}"

echo "-------------------------------------------"
echo "Significance Check using --algo fixed"
echo "Setting NoSC_f = ${NoSC_POINT}"
echo ""

combine -M MultiDimFit "${WORKSPACE}" \
    -t -1 \
    --redefineSignalPOIs NoSC_f \
    --setParameters $(set_params ${NoSC_f}) \
    --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} \
    $(range_args "${RANGES}") \
    --algo fixed --fixedPointPOIs NoSC_f=${NoSC_POINT}\
    -n ${SIGNIFICANCE_OUTNAME}

echo ""
echo "=================================================================================="
echo "Outputs generated:"
echo "  - higgsCombine${SENSITIVITY_OUTNAME}.MultiDimFit.mH120.root"
echo "  - higgsCombine${SIGNIFICANCE_OUTNAME}.MultiDimFit.mH120.root"
echo "=================================================================================="
echo ""
echo "Run the following command to create the plot of the likelihood scan:"
echo "plot1DScan.py higgsCombine${SENSITIVITY_OUTNAME}.MultiDimFit.mH120.root --POI NoSC_f -o LikelihoodScan_NoSC_f_${NoSC_f}"

# Print significance results from both methods
echo "--------------------------------------------------------------------------------------------------------------------"
echo "Running python snippets to extract Significance from grid scan and fixed point output"
echo ""
echo "Signigicance of grid point nearest NoSC_f=${NoSC_f} is given by the square root of 2*deltaNLL wrt to this NoSC_f point."
echo ""
python3 -c "
import ROOT
f = ROOT.TFile.Open('higgsCombine${SENSITIVITY_OUTNAME}.MultiDimFit.mH120.root')
t = f.Get('limit')
best = min(((abs(e.NoSC_f - 1.0), e.deltaNLL) for e in t), key=lambda x: x[0])
print('closest scanned point to NoSC_f=1: distance=%.4f  deltaNLL=%.4f' % best)
print('Expected significance (grid scan) = %.3f sigma' % (2*best[1])**0.5)
"
echo ""

# Output: 
# closest scanned point to NoSC_f=1: distance=0.0025  deltaNLL=7.8883
# Expected significance (grid scan) = 3.972 sigma

echo "-------------------------------------------------------"
echo "Signigicance of the fixed point NoSC_f=${NoSC_f} is given by the square root of 2*deltaNLL wrt to this NoSC_f point."
echo ""
python3 -c "
import ROOT
f = ROOT.TFile.Open('higgsCombine${SIGNIFICANCE_OUTNAME}.MultiDimFit.mH120.root')
t = f.Get('limit')
best = min(((abs(e.NoSC_f - 1.0), e.deltaNLL) for e in t), key=lambda x: x[0])
print('Expected significance (fixed point) = %.3f sigma' % (2*best[1])**0.5)
"
echo ""

# Output:
# Expected significance (fixed point) = 3.982 sigma