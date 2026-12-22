#!/usr/bin/env bash

# Exit immediately if any command fails
set -e

# Default name for workspace
WORKSPACE="workspace.root"
FREEZE=""
EXTRA_SET=""
EXTRA_ARGS=""
RANGES=""

# Print usage instructions
usage() {
    echo "Usage: $0 [-w|--workspace PATH] [-z|--freeze P1,P2] [-S|--set K=V,...] [-x|--extra \"ARGS\"] [-R|--ranges P=lo,hi:...]"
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

NO_SC_f_VALS=(-1.0 -0.5 0.0 0.5 1.0)

# Print input parameters
echo ""
echo "Target Workspace: ${WORKSPACE}"
echo "Injecting NoSC_f values: ${NO_SC_f_VALS[@]}"
echo "Frozen parameters: ${FREEZE_LIST}   extra settings: ${EXTRA_SET:-none}   extra args: ${EXTRA_ARGS:-none}"
echo ""


# Runs FitDiagnostics method for NoSC_f = -1.0, -0.5, 0.0, 0.5, 1.0

for val in "${NO_SC_f_VALS[@]}"; do
  echo "-------------------------------------------"
  echo "Running FitDiagnositcs with NoSC_f = ${val}"
  combine -M FitDiagnostics ${WORKSPACE} \
      -t 1000 --saveToys -v -1 \
      --redefineSignalPOIs NoSC_f \
      --setParameters $(set_params ${val}) --freezeParameters ${FREEZE_LIST} ${EXTRA_ARGS} $(range_args "${RANGES}") \
      -n .PullStudy_${val}
done

echo ""
echo "-------------------------------------------"
echo "Run plot_FitDiagnostic_Pullplot.py to visualize the results."
echo ""

python3 plot_FitDiagnostic_Pullplot.py