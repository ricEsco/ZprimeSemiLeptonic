#!/usr/bin/env bash
# =================================================================================================================== #
# Fit to the unblinded sideband (SB) data with the signal-region (SR) bins masked, and the snapshot for the
# "realistic expected" results.
#
# Blinding: the reco sideband also contains gen-SR events (~17%), on which NoSC_f acts. NoSC_f (the POI) is therefore
# FROZEN at 0 (SM) in every fit to data here and never reported. NoSC_f_SB, the nuisances and the goodness of fit are
# free to look at.
#
#   1) MultiDimFit on data, SR masked, NoSC_f = 0 frozen, POI = NoSC_f_SB (--algo singles) + --saveWorkspace
#        -> higgsCombine.SidebandFit.MultiDimFit.mH120.root: workspace with the post-fit snapshot "MultiDimFit"
#           (NoSC_f_SB and all nuisances at their sideband-data values; used by the realistic-expected steps)
#   2) FitDiagnostics on data, same settings      -> fitDiagnostics.SidebandFit.root (nuisance pulls, fit_s)
#   3) optional: saturated goodness of fit on data and <N> frequentist toys, SR masked in the fit AND in the test statistic
#        -> higgsCombine.SidebandGoF_data.GoodnessOfFit.mH120.root, higgsCombine.SidebandGoF_toys.GoodnessOfFit.mH120.<seed>.root
#      and the plot of the test-statistic distribution of the toys with the observed value and the p-value
#      (CombineHarvester: combineTool.py -M CollectGoodnessOfFit + plotGof.py)
#        -> gof_sideband.json, GoF_sideband_saturated.{pdf,png}
#
# The workspace must be built with text2workspace.py --channel-masks (runBlindedResults.sh step 3 does this).
#
# usage: bash run_sidebandFit.sh -m mask_UL18_muon_SR,mask_UL18_electron_SR [-w workspace.root] [-g 500]
# =================================================================================================================== #
set -e

WORKSPACE="workspace.root"
MASKS=""
GOF_TOYS="0"
SEED="123456"
RANGES=""

usage() {
    echo "Usage: $0 -m MASKS [-w|--workspace PATH] [-g|--gof-toys N]"
    echo "  -m, --masks      Comma-separated mask parameters of the SR bins, e.g. mask_UL18_muon_SR,mask_UL18_electron_SR"
    echo "  -w, --workspace  Workspace built with --channel-masks (Default: workspace.root)"
    echo "  -g, --gof-toys   Number of toys for the saturated goodness of fit (Default: 0 = skip the GoF)"
    echo "  -R, --ranges     --setParameterRanges entries, e.g. NoSC_f=-4,4:NoSC_f_SB=-4,4 (Default: none)"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case $1 in
        -m|--masks)     MASKS="$2";     shift 2 ;;
        -w|--workspace) WORKSPACE="$2"; shift 2 ;;
        -g|--gof-toys)  GOF_TOYS="$2";  shift 2 ;;
        -R|--ranges)    RANGES="$2";    shift 2 ;;
        -h|--help)      usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

[ -n "${MASKS}" ] || { echo "Error: no SR masks given (-m)"; usage; }
[ -f "${WORKSPACE}" ] || { echo "Error: Workspace file '${WORKSPACE}' not found!"; exit 1; }
if [ "${GOF_TOYS}" -gt 0 ]; then
    for tool in combineTool.py plotGof.py; do
        command -v ${tool} > /dev/null || { echo "Error: ${tool} not found (CombineHarvester), needed for the GoF plot"; exit 1; }
    done
fi

# SR masked, r = 1 and NoSC_f = 0 (SM) frozen in every fit to data
MASK_SET=""
for m in ${MASKS//,/ }; do MASK_SET="${MASK_SET},${m}=1"; done
SET_PARAMS="r=1,NoSC_f=0${MASK_SET}"
FREEZE="r,NoSC_f"
RANGE_ARGS=""
[ -n "${RANGES}" ] && RANGE_ARGS="--setParameterRanges ${RANGES}"   # shapeU parameters are created with range [-1, 1]

echo ""
echo "Target Workspace: ${WORKSPACE}"
echo "Masked SR bins:   ${MASKS}"
echo "Fixed:            ${SET_PARAMS}   (frozen: ${FREEZE})"
echo ""

# -----------------------------------------------------------------------------
# 1) Best fit and 68% interval of NoSC_f_SB on sideband data, saving the post-fit snapshot
echo "-------------------------------------------------------------------------"
echo "MultiDimFit on sideband data (POI NoSC_f_SB, --algo singles, --saveWorkspace)"
echo ""
combine -M MultiDimFit ${WORKSPACE} \
    --redefineSignalPOIs NoSC_f_SB \
    --setParameters ${SET_PARAMS} \
    --freezeParameters ${FREEZE} ${RANGE_ARGS} \
    --algo singles --robustFit 1 \
    --saveWorkspace \
    -n .SidebandFit
echo ""

# -----------------------------------------------------------------------------
# 2) Nuisance pulls on sideband data (signal+background fit = NoSC_f_SB floating)
echo "-------------------------------------------------------------------------"
echo "FitDiagnostics on sideband data (pulls)"
echo ""
combine -M FitDiagnostics ${WORKSPACE} \
    --redefineSignalPOIs NoSC_f_SB \
    --setParameters ${SET_PARAMS} \
    --freezeParameters ${FREEZE} ${RANGE_ARGS} \
    --skipBOnlyFit --robustFit 1 \
    -n .SidebandFit
echo ""

# -----------------------------------------------------------------------------
# 3) Saturated goodness of fit on sideband data (optional)
if [ "${GOF_TOYS}" -gt 0 ]; then
    echo "-------------------------------------------------------------------------"
    echo "GoodnessOfFit (saturated) on sideband data and ${GOF_TOYS} toys"
    echo ""
    combine -M GoodnessOfFit ${WORKSPACE} --algo saturated \
        --setParameters ${SET_PARAMS} \
        --freezeParameters ${FREEZE} ${RANGE_ARGS} \
        -n .SidebandGoF_data
    combine -M GoodnessOfFit ${WORKSPACE} --algo saturated \
        --setParameters ${SET_PARAMS} \
        --freezeParameters ${FREEZE} ${RANGE_ARGS} \
        -t ${GOF_TOYS} --toysFrequentist -s ${SEED} \
        -n .SidebandGoF_toys
    echo ""

    # test-statistic distribution of the toys, observed value and p-value
    echo "-------------------------------------------------------------------------"
    echo "Collecting the GoF results and plotting the test-statistic distribution"
    echo ""
    combineTool.py -M CollectGoodnessOfFit \
        --input higgsCombine.SidebandGoF_data.GoodnessOfFit.mH120.root higgsCombine.SidebandGoF_toys.GoodnessOfFit.mH120.${SEED}.root \
        -m 120.0 -o gof_sideband.json
    plotGof.py gof_sideband.json --statistic saturated --mass 120.0 -o GoF_sideband_saturated
    echo ""
fi

echo "=================================================================================="
echo "Outputs generated:"
echo "  - higgsCombine.SidebandFit.MultiDimFit.mH120.root   (post-fit snapshot 'MultiDimFit' for the realistic-expected steps)"
echo "  - fitDiagnostics.SidebandFit.root                    (fit_s: nuisance pulls)"
if [ "${GOF_TOYS}" -gt 0 ]; then
    echo "  - higgsCombine.SidebandGoF_data.GoodnessOfFit.mH120.root"
    echo "  - higgsCombine.SidebandGoF_toys.GoodnessOfFit.mH120.${SEED}.root"
    echo "  - gof_sideband.json, GoF_sideband_saturated.{pdf,png}   (test-statistic distribution, observed value, p-value)"
fi
echo "=================================================================================="
