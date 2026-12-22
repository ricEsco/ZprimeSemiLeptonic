#!/usr/bin/env bash
# =================================================================================================================== #
# Saturated goodness of fit of the signal region on DATA: first step of the unblinding.
#
# The model is fitted to all bins (SR and SB, every mask 0: --setParametersForFit) and the test statistic is evaluated
# on the SR bins only (SB bins masked: --setParametersForEval), for the data and for <N> frequentist toys.
# NoSC_f floats in the fits (the default, so the test does not assume a value of the POI) and is never printed:
# GoodnessOfFit reports only the test statistic. With --freeze-poi it is fixed at 0 (SM) instead.
#
# Needs the SR data in the workspace: build the SR templates with 
# buildCombineInput.py --tag SR --unblind --force-unblind-sr 
# (runBlindedResults.sh step 10 refuses a card whose SR data_obs is still the sum of MC) and a
# workspace with --channel-masks.
#
# Outputs: higgsCombine.SRGoF_data.GoodnessOfFit.mH120.root, higgsCombine.SRGoF_toys.GoodnessOfFit.mH120.<seed>.root,
#          gof_SR.json, GoF_SR_saturated.{pdf,png} (toy distribution, observed value, p-value)
#
# usage: bash run_signalRegionGoF.sh -e mask_UL18_muon_SB,mask_UL18_electron_SB [-w workspace.root] [-g 500] [-R ...]
# =================================================================================================================== #
set -e

WORKSPACE="workspace.root"
EVAL_MASKS=""
GOF_TOYS="500"
SEED="123456"
RANGES=""
FREEZE_POI=0

usage() {
    echo "Usage: $0 -e MASKS [-w|--workspace PATH] [-g|--gof-toys N] [-R|--ranges P=lo,hi:...] [--freeze-poi]"
    echo "  -e, --eval-masks Comma-separated masks of the bins left out of the test statistic (the SB bins),"
    echo "                   e.g. mask_UL18_muon_SB,mask_UL18_electron_SB"
    echo "  -w, --workspace  Workspace built with --channel-masks (Default: workspace.root)"
    echo "  -g, --gof-toys   Number of frequentist toys (Default: 500)"
    echo "  -R, --ranges     --setParameterRanges entries (shapeU parameters start at [-1,1]) (Default: none)"
    echo "      --freeze-poi Fix NoSC_f at 0 (SM) instead of letting it float"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case $1 in
        -e|--eval-masks) EVAL_MASKS="$2"; shift 2 ;;
        -w|--workspace)  WORKSPACE="$2";  shift 2 ;;
        -g|--gof-toys)   GOF_TOYS="$2";   shift 2 ;;
        -R|--ranges)     RANGES="$2";     shift 2 ;;
        --freeze-poi)    FREEZE_POI=1;    shift ;;
        -h|--help)       usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

[ -f "${WORKSPACE}" ] || { echo "Error: Workspace file '${WORKSPACE}' not found!"; exit 1; }
for tool in combine combineTool.py plotGof.py; do
    command -v ${tool} > /dev/null || { echo "Error: ${tool} not found"; exit 1; }
done

# fit: every bin (masks 0); evaluation: SR bins only (SB masks 1)
FIT_MASKS=""
EVAL_SET=""
for m in ${EVAL_MASKS//,/ }; do
    FIT_MASKS="${FIT_MASKS:+${FIT_MASKS},}${m}=0"
    EVAL_SET="${EVAL_SET:+${EVAL_SET},}${m}=1"
done
if [ ${FREEZE_POI} -eq 1 ]; then
    SET_PARAMS="r=1,NoSC_f=0"; FREEZE="r,NoSC_f"; POI_TEXT="NoSC_f fixed at 0 (SM)"
else
    SET_PARAMS="r=1";          FREEZE="r";        POI_TEXT="NoSC_f floating (value not reported)"
fi
RANGE_ARGS=""
[ -n "${RANGES}" ] && RANGE_ARGS="--setParameterRanges ${RANGES}"
EVAL_ARGS=()
[ -n "${EVAL_MASKS}" ] && EVAL_ARGS=(--setParametersForFit "${FIT_MASKS}" --setParametersForEval "${EVAL_SET}")

echo ""
echo "Target Workspace:          ${WORKSPACE}"
echo "Bins left out of the test: ${EVAL_MASKS:-none (all bins evaluated)}"
echo "POI:                       ${POI_TEXT}"
echo "Toys:                      ${GOF_TOYS} (frequentist, seed ${SEED})"
echo ""

echo "-------------------------------------------------------------------------"
echo "GoodnessOfFit (saturated), data"
echo ""
combine -M GoodnessOfFit ${WORKSPACE} --algo saturated \
    --setParameters ${SET_PARAMS} --freezeParameters ${FREEZE} ${RANGE_ARGS} \
    "${EVAL_ARGS[@]}" \
    -n .SRGoF_data
echo ""

echo "-------------------------------------------------------------------------"
echo "GoodnessOfFit (saturated), ${GOF_TOYS} toys"
echo ""
combine -M GoodnessOfFit ${WORKSPACE} --algo saturated \
    --setParameters ${SET_PARAMS} --freezeParameters ${FREEZE} ${RANGE_ARGS} \
    "${EVAL_ARGS[@]}" \
    -t ${GOF_TOYS} --toysFrequentist -s ${SEED} \
    -n .SRGoF_toys
echo ""

echo "-------------------------------------------------------------------------"
echo "Collecting the results and plotting the test-statistic distribution"
echo ""
combineTool.py -M CollectGoodnessOfFit \
    --input higgsCombine.SRGoF_data.GoodnessOfFit.mH120.root higgsCombine.SRGoF_toys.GoodnessOfFit.mH120.${SEED}.root \
    -m 120.0 -o gof_SR.json
plotGof.py gof_SR.json --statistic saturated --mass 120.0 -o GoF_SR_saturated

echo ""
echo "=================================================================================="
echo "Outputs generated:"
echo "  - higgsCombine.SRGoF_data.GoodnessOfFit.mH120.root"
echo "  - higgsCombine.SRGoF_toys.GoodnessOfFit.mH120.${SEED}.root"
echo "  - gof_SR.json, GoF_SR_saturated.{pdf,png}   (test-statistic distribution, observed value, p-value)"
echo "=================================================================================="
