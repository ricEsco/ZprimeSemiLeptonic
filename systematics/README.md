# Blinded Combine results for the entanglement analysis

This folder turns the UL18 Analysis output into the expected (blinded) Combine results:

- expected sensitivity scan and likelihood plot
- expected significance of the no-spin-correlation hypothesis (`NoSC_f = 1`)
- impacts
- pull study with 1000 toys per injected `NoSC_f` value
- a fit to the unblinded sideband data, and "realistic expected" results built from it

There are four commands:

1. `buildCombineInput.py` builds the templates (one fit region and lepton channel at a time).
2. `buildDatacard.py` writes the datacard.
3. `combineChannels.sh` combines the cards (SR and SB, muon and electron).
4. `runBlindedResults.sh` runs everything that depends on the datacard.

## Fit model

The fit uses four bins: the reco signal region (SR) and the reco sideband (SB) of the Merged topology, for each lepton channel (`UL18_muon_SR`, `UL18_muon_SB`, `UL18_electron_SR`, `UL18_electron_SB`). The regions are defined in `include/EntanglementRegions.h`: SR is m_tt > 800 GeV and |cos θ*| < 0.4; SB is m_tt > `SidebandMttMin` and |cos θ*| < `SidebandCosThetaMax` outside the SR (600 GeV and 0.6, set in the Analysis config).

The spin correlation of the signal (TTbar) has two unconstrained parameters, declared as `shapeU` (see "Unconstrained shape parameters" below):

| Parameter | Varies | Templates | Role |
|---|---|---|---|
| `NoSC_f` | events generated in the gen SR | `<region>_SC_NoSC_up/down` | POI: parton-level entanglement in the SR |
| `NoSC_f_SB` | events generated in the gen sideband | `<region>_SC_NoSC_genSideband_up/down` | nuisance, constrained mainly by the reco sideband |

Events generated outside both regions keep the SM spin correlation. The NoSC weight is linear in f and its up/down variations are mirror images, so the template is exactly `nominal + NoSC_f × ΔSR + NoSC_f_SB × ΔSB` in every bin.

Two schemes, from the same workspace:

- **Option (b), baseline:** `NoSC_f` and `NoSC_f_SB` both float.
- **Option (a), cross-check:** `NoSC_f_SB` frozen at 0 (`runBlindedResults.sh -z NoSC_f_SB`): only the gen-SR events are reweighted, events that migrated in from the sideband keep the SM correlation. The single-region SR fit (the SR card alone) is option (a) without the sideband channels.

**Blinding.** The SR stays blinded (`data_obs` = sum of MC). The sideband is unblinded from the start. About 17% of the reco sideband comes from the gen SR, on which `NoSC_f` acts, so every fit to sideband data keeps `NoSC_f` frozen at 0 and never reports it (`run_sidebandFit.sh`). `buildCombineInput.py` refuses `--unblind` for the SR unless `--force-unblind-sr` is also given.

The first two are kept as standalone commands on purpose, so the templates and the datacard can be checked by hand before any fit is run.

## Contents

| File | Purpose |
|---|---|
| `buildCombineInput.py` | Sums the Analysis job outputs into Combine templates (all systematic variations) plus a JSON summary |
| `buildDatacard.py` | Writes the datacard from the JSON summary |
| `combineChannels.sh` | Combines any number of single-bin cards with `combineCards.py`, keeping the bin names |
| `runBlindedResults.sh` | **Driver:** workspace, sideband fit, significance, likelihood plot, impacts, pull study |
| `run_sidebandFit.sh` | Fit to the sideband data with the SR masked, pulls, goodness of fit, post-fit snapshot (called by the driver) |
| `run_scanBreakdown.sh` | Likelihood scans with nuisance groups frozen cumulatively + `plot1DScan.py --breakdown` (called by the driver, step 9) |
| `run_signalRegionGoF.sh` | Saturated goodness of fit of the signal region on data, first unblinding step (called by the driver, step 10) |
| `run_expectedSensitivitySignificance.sh` | Grid scan and fixed-point fit (called by the driver) |
| `run_impacts.sh` | Initial fit, per-nuisance fits, impacts JSON and plot (called by the driver) |
| `run_fitDiagnostic_forPullTest.sh` | FitDiagnostics toys for `NoSC_f` = −1, −0.5, 0, 0.5, 1 (called by the driver) |
| `plot_FitDiagnostic_Pullplot.py` | Pull histograms with a Gaussian fit (called by the pull script) |
| `summarizeCombineResults.py` | Writes the short text summary for each step |

The Combine settings (grid range and points, injected values, number of toys, seeds) are only in the `run_*` scripts. The driver doesn't change them.

## Requirements

- A Combine release with CombineHarvester. `cmsenv` must be done before running anything, so that `text2workspace.py`, `combine`, `combineTool.py`, `plot1DScan.py` and `plotImpacts.py` are on the `PATH`. The driver checks for them before it starts.
- Python 3 with PyROOT. The pull plots also need `uproot`, `numpy`, `scipy` and `matplotlib`.

## Workflow

Set `<lep>` to `muon` or `electron`. Each channel and region is built separately.

### 1. Build the templates

```bash
python3 buildCombineInput.py --channel <lep> --tag SR             # signal region, blinded
python3 buildCombineInput.py --channel <lep> --tag SB --unblind   # sideband, real data
```

Options: `[--region Merged] [--observable ...] [--rebin 4] [--output file.root]`. The observable follows from the tag (`cHel_P3n_Mtt800_Inf_cosThetaLT0p4` for SR, `cHel_P3n_Sideband` for SB).

- **Inputs:**
  - Analysis job outputs in `ANALYSIS_DIR`;
  - Preselection outputs in `PRESELECTION_DIR`, used only for the inclusive sums that normalise the theory variations.
- **Writes, in `OUTPUT_DIR`:**
  - `<observable>_<region>_UL18_<lep>_<tag>.root` with the nominal templates, `data_obs` and the `<process>_<nuisance>Up/Down` shapes, for the bin `UL18_<lep>_<tag>`;
  - a matching `.json` summary.
- **`data_obs`** is the sum of MC by default (blinded). With `--unblind` it is the real data, and the ROOT file and datacard header record which mode was used.
- **Check before going further:** the printed yield table, the normalisation factors of the theory variations, the list of shape nuisances for each process, and the line `signal-shape parameters on TTbar: NoSC_f, NoSC_f_SB`.

### 2. Write the datacard

```bash
python3 buildDatacard.py <OUTPUT_DIR>/<observable>_<region>_UL18_<lep>.json [--output datacard.txt]
```

- Writes `UL18<lep>_<tag>_datacard.txt` next to the ROOT file. The shape lines come from the JSON, so the datacard lists exactly the shapes in the ROOT file.
- The datacard contains:
  - luminosity and cross-section uncertainties as `lnN`;
  - `NoSC_f` and `NoSC_f_SB` as `shapeU` (unconstrained);
  - nuisance groups (`<name> group = ...`, `GROUPS` in `buildDatacard.py`): by default `syst` (every systematic uncertainty) and `sideband` (`NoSC_f_SB`). Combine adds the group `autoMCStats` itself. `combineCards.py` merges groups of the same name;
  - `autoMCStats 0`.

### 2b. Combine the four cards

```bash
bash combineChannels.sh -o UL18_combined_datacard.txt \
     <muon>/UL18muon_SR_datacard.txt <muon>/UL18muon_SB_datacard.txt \
     <electron>/UL18electron_SR_datacard.txt <electron>/UL18electron_SB_datacard.txt
```

Each card is passed to `combineCards.py` as `<bin>=<card>`, so the combined card keeps the bin names (`combineCards.py` would otherwise call them `ch1`, `ch2`, ...). The SR bins can then be masked by name (`mask_UL18_muon_SR`). The script refuses two cards with the same bin, and prints the bin/process block, the `flatParam` lines (none expected with `shapeU`) and the masks.

### 3–8. Run the Combine steps

```bash
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o WORKDIR [-s STEPS] [-f 0] [-r] [-z NoSC_f_SB] [-g 500]
```

| Option | Default | Meaning |
|---|---|---|
| `-d, --datacard` | required | Datacard from step 2 or 2b |
| `-o, --workdir` | the datacard's directory | Where all Combine outputs, logs and summaries go. **Use one per mode**: the output file names do not depend on the mode |
| `-s, --steps` | `3,4,5,6,7` (with `-r`: `3,8,4,5,6,7`) | Steps to run, in the order given |
| `-f, --nosc-f` | `0` | `NoSC_f` of the Asimov dataset in steps 4–6 |
| `-r, --realistic` | off | Steps 4–7 from the sideband-data snapshot of step 8 (realistic expected) |
| `-z, --freeze` | none | Parameters frozen at 0 in steps 4–7; `NoSC_f_SB` gives option (a) |
| `-g, --gof-toys` | `0` | Toys for the saturated goodness of fit in step 8 (0: skipped) |

The driver copies the `run_*` scripts and the pull plotter into the working directory and runs every step from there.

The four runs for the migration comparison:

```bash
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o optB                    # option (b), pre-fit Asimov
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o optA -z NoSC_f_SB       # option (a), pre-fit Asimov
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o optB_realistic -r -g 500   # option (b), realistic expected
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o optA_realistic -r -z NoSC_f_SB   # option (a), realistic expected
```

| Step | Command run | Main outputs |
|---|---|---|
| 3 workspace | `text2workspace.py <datacard> --channel-masks --out=workspace.root` | `workspace.root` |
| 9 breakdown | `run_scanBreakdown.sh -m <step-4 scan> -G syst:autoMCStats` | `higgsCombine.Breakdown<i>_NoSC_f_<f>.MultiDimFit.mH120.root`, `Breakdown_NoSC_f_<f>.{pdf,png}` |
| 10 SR goodness of fit (data) | `run_signalRegionGoF.sh -e <SB masks> -g <N>` | `higgsCombine.SRGoF_{data,toys}...root`, `gof_SR.json`, `GoF_SR_saturated.{pdf,png}` |
| 8 sideband fit | `run_sidebandFit.sh -w workspace.root -m <SR masks> -g <N>` | `higgsCombine.SidebandFit.MultiDimFit.mH120.root` (post-fit snapshot), `fitDiagnostics.SidebandFit.root`, GoF files, `GoF_sideband_saturated.{pdf,png}` |
| 4 significance | `run_expectedSensitivitySignificance.sh -w workspace.root -f <f>` | `higgsCombine.ExpectedSensitivityScan_NoSC_f_<f>.MultiDimFit.mH120.root`, `higgsCombine.ExpectedSignificance_fixedPoint_NoSC_f_1.0.MultiDimFit.mH120.root` |
| 5 likelihood scan | `plot1DScan.py <scan file> --POI NoSC_f -o LikelihoodScan_NoSC_f_<f>` | `LikelihoodScan_NoSC_f_<f>.{png,pdf}` |
| 6 impacts | `run_impacts.sh -w workspace.root -f <f>` | `Impacts_NoSC_f_<f>.json`, `Impacts_NoSC_f_<f>.pdf`, `higgsCombine_initialFit_*`, `higgsCombine_paramFit_*` |
| 7 pull study | `run_fitDiagnostic_forPullTest.sh -w workspace.root` | `fitDiagnostics.PullStudy_<f>.root`, `higgsCombine.PullStudy_<f>.FitDiagnostics.mH120.123456.root`, `FitDiagnostics_Pull_f_<f>.png` |

## Logs and summaries

The full console output of each step goes to a log file. The console itself only shows progress and the summaries.

```
WORKDIR/
├── SUMMARY.txt                  all step summaries in one file (rebuilt after every step)
├── summaries/stepN_<name>.txt   one short summary per step
└── logs/stepN_<name>.log        complete console output of each step
```

| Step | What its summary contains |
|---|---|
| 3 | Datacard header (blinded or unblinded, region, observable), processes, number of `lnN`/`shape`/`shapeU`/`flatParam` nuisances, workspace size, and the warnings and errors from `text2workspace` with counts |
| 9 | 68% half widths of the main and group-frozen scans and the quadrature breakdown (e.g. Syst, MC stat, Stat) with each component's share of the variance |
| 10 | Test statistic on data, number of toys, toy mean and p-value of the SR goodness of fit |
| 8 | `NoSC_f_SB` on sideband data with its 68% interval, fit status, number of nuisances pulled by more than 1σ and 2σ, the 15 largest pulls with their constraints, and the goodness-of-fit p-value |
| 4 | The lines printed by `run_expectedSensitivitySignificance.sh`: the closest scanned point to `NoSC_f = 1`, and the expected significance from the grid scan and from the fixed point |
| 5 | From the scan: best fit, 68% and 95% CL intervals (2ΔNLL = 1 and 3.84), and 2ΔNLL at `NoSC_f` = 0 and 1 |
| 6 | Post-fit `NoSC_f` and the 20 nuisances with the largest impact, each with its pull, constraint (post-fit / pre-fit width) and ± impact |
| 7 | For each injected value: converged toys (and fraction of 1000), pull mean and pull width with their errors, and an `ok`/`CHECK` flag (flagged if the mean is more than 2 standard errors from 0, or the width more than 2 from 1) |

If a step fails, the driver stops, prints the last lines of that step's log and returns the step's exit code. The summaries of the steps that already finished are kept.

## Rerunning parts

Steps can be rerun on their own. The driver refuses to start a step whose input file is missing.

```bash
bash runBlindedResults.sh -d datacard.txt -s 6        # only the impacts
bash runBlindedResults.sh -d datacard.txt -s 4,5      # scan and its plot, e.g. after changing the grid in run_*.sh
bash runBlindedResults.sh -d datacard.txt -s 3        # rebuild the workspace after a new datacard
```

- Step 5 reads the scan file from step 4.
- Steps 4, 6 and 7 read `workspace.root` from step 3.
- After changing a datacard, rerun from step 3.

## Sideband fit and realistic expected results (step 8, `-r`)

`run_sidebandFit.sh` fits the sideband data with the SR bins masked (`mask_UL18_<lep>_SR=1`), `r = 1` and `NoSC_f = 0` frozen:

1. `MultiDimFit --algo singles --saveWorkspace` with `NoSC_f_SB` as POI: its best fit and 68% interval on sideband data, and the post-fit snapshot `MultiDimFit`.
2. `FitDiagnostics` with the same settings: nuisance pulls (`fit_s`).
3. With `-g N`: the saturated goodness of fit on the sideband data and on N frequentist toys. The SR stays masked in the fit and in the test statistic, so the GoF tests the sideband only. `combineTool.py -M CollectGoodnessOfFit` and `plotGof.py` (CombineHarvester) then draw the test-statistic distribution of the toys with the observed value and the p-value: `GoF_sideband_saturated.{pdf,png}`.

With `-r`, steps 4–7 read that snapshot (`--snapshotName MultiDimFit --toysFrequentist --bypassFrequentistFit`) and set the SR masks back to 0. The Asimov dataset and the toys are then generated with `NoSC_f_SB` and all nuisances at their sideband-data values, and `NoSC_f` at the requested value. The SR data are never read.

## Unconstrained shape parameters (`shapeU`)

`NoSC_f` and `NoSC_f_SB` must have no prior. A `shape` line always gives its parameter a unit-Gaussian constraint term in Combine, and a `flatParam` line does not remove it: `flatParam` only marks an existing parameter (`python/ModelTools.py`, `doNuisances` and `doModelConfigs`). Datacards written before this change (`shape` + `flatParam`) therefore had a unit-Gaussian prior on both parameters; the driver warns when it sees one. Check a workspace with:

```bash
python3 -c "import ROOT; w=ROOT.TFile.Open('workspace.root').Get('w'); c=w.pdf('model_s').getComponents(); print([(n, w.pdf(n+'_Pdf').ClassName() if c.find(n+'_Pdf') else None) for n in ('NoSC_f','NoSC_f_SB')])"
```

(`RooUniform` or `None`: unconstrained; `SimpleGaussianConstraint` or `RooGaussian`: unit-Gaussian prior.)

`shapeU` uses the same vertical template morphing as `shape` but a flat (`Uniform`) constraint term. Combine creates the parameter with range [-1, 1], so the driver passes `--setParameterRanges NoSC_f=-4,4:NoSC_f_SB=-4,4` to every fit (the range of a `shape` parameter); the grid scan keeps its own `NoSC_f` range. The flat term does not depend on the range.

## Uncertainty breakdown (step 9)

```bash
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o optB -s 4,9               # after step 3
bash runBlindedResults.sh -d UL18_combined_datacard.txt -o optB -s 9 -G syst:autoMCStats:sideband
```

The groups in `-G` are frozen cumulatively, in the given order, in likelihood scans with the same Asimov dataset, frozen parameters, ranges and (with `-r`) snapshot as the step-4 scan; frozen nuisances sit at their best-fit values. `plot1DScan.py --breakdown` then subtracts the 68% widths in quadrature:

| Scan | Frozen | Width |
|---|---|---|
| main (step 4) | nothing | total |
| 1 | `syst` | data stat. + MC stat. |
| 2 | `syst`, `autoMCStats` | data stat. |

Syst = √(total² − w₁²), MC stat = √(w₁² − w₂²), Stat = w₂. `NoSC_f_SB` is in no default stage, so it counts as statistical: it is measured from the sideband data like a floating normalisation. `-G syst:autoMCStats:sideband` splits it off as its own component. Finer splits: add groups to `GROUPS` in `buildDatacard.py` (examples there), rebuild the datacards and list them in `-G`.

## Signal-region goodness of fit on data (step 10, first unblinding step)

This step reads the **real SR data**. It is never part of the default steps and refuses to run unless every SR bin of the datacard has real data (`TNamed blinded = false` in its shapes file).

```bash
for lep in muon electron; do
    python3 buildCombineInput.py --channel $lep --tag SR --unblind --force-unblind-sr --output-dir <UNBLINDED_DIR>/{lep}/
    python3 buildCombineInput.py --channel $lep --tag SB --unblind                    --output-dir <UNBLINDED_DIR>/{lep}/
done
# datacards from the JSON files in <UNBLINDED_DIR>, combineChannels.sh, then:
bash runBlindedResults.sh -d <UNBLINDED_DIR>/UL18_combined_datacard.txt -o srgof -s 3,10 [--sr-gof-toys 500] [--sr-gof-freeze-poi]
```

- **Test:** saturated goodness of fit. The model is fitted to all bins (SR and SB: `--setParametersForFit mask_*_SB=0`), and the test statistic is evaluated on the SR bins only (`--setParametersForEval mask_*_SB=1`), for the data and for N frequentist toys. `plotGof.py` draws the toy distribution with the observed value and the p-value (`GoF_SR_saturated.{pdf,png}`).
- **POI:** `NoSC_f` floats by default, so the test does not assume a value of the POI; `GoodnessOfFit` reports only the test statistic, never the fitted `NoSC_f`. `--sr-gof-freeze-poi` fixes it at 0 (a test of the SM hypothesis instead).
- **Keep the unblinded inputs apart:** use their own `--output-dir` and work directory. The plotting scripts would show the SR data if pointed at them.

## Alternative sideband definitions (e.g. the full complement of the SR)

The sideband edges are set in the Analysis config (`SidebandMttMin`, `SidebandCosThetaMax`); `0.0` and `1.0` make the sideband the full complement of the SR. A run with other edges goes to its own Analysis directory, and its templates to their own output directory:

```bash
NEWANA=/data/dust/user/ricardo/output_uhh2_Entanglement_Reco/noDNN/UL18/{lep}/workdir_Analysis_UL18_{lep}/
NEWOUT=/data/dust/user/ricardo/Combine/CMSSW_16_0_0/src/EntanglementAnalysis/UL18_SBcomplement/{lep}/
for lep in muon electron; do
    python3 buildCombineInput.py --channel $lep --tag SR --analysis-dir $NEWANA --output-dir $NEWOUT \
            --fallback-analysis-dir "/data/dust/group/cms/zprime-uhh/Analysis_SC/UL18/{lep}/workdir_Analysis_UL18_{lep}/"
    python3 buildCombineInput.py --channel $lep --tag SB --unblind --analysis-dir $NEWANA --output-dir $NEWOUT
done
```

- **SR:** only the signal's `NoSC_genSideband` templates depend on the sideband edges (the gen sideband changes with them). The reco SR and every background's SR template do not, so samples missing in `--analysis-dir` may come from `--fallback-analysis-dir` (the run with the default edges). The signal must be in `--analysis-dir`; the script never takes it from the fallback.
- **SB:** the reco sideband itself changes, so every sample and the data must come from `--analysis-dir`; `--fallback-analysis-dir` is refused for `--tag SB`.
- The JSON summary records the Analysis directory, the fallback and the samples read from it. The build prints them too.

Then build the datacards from the JSON files in `$NEWOUT`, combine the four cards and run the driver with its own work directories, exactly as for the default definition. The plotting scripts read these inputs with `--input-dir $NEWOUT`.

## Combining channels

The channels are combined at the **datacard level** with Combine's own `combineCards.py` (step 2b), not by merging histograms into one bin. The combined likelihood is the product of the per-bin likelihoods. Parameters and nuisances are correlated between bins purely by having the same name, which `buildCombineInput.py` already arranges:

- shared by all bins: lumi, pu, prefiring, btag_*, ttag_*, nnloQCD, ewk, muR/muF/isr/fsr/pdf, `NoSC_f`, `NoSC_f_SB`;
- per lepton (`EXPERIMENTAL["muon"]` / `EXPERIMENTAL["electron"]`): `mu_*` vs `ele_*`.

The SR-only cross-check (option (a) without the sideband channels) combines just the two SR cards:

```bash
bash combineChannels.sh -o UL18_SRonly_datacard.txt UL18muon_SR_datacard.txt UL18electron_SR_datacard.txt
bash runBlindedResults.sh -d UL18_SRonly_datacard.txt -o SRonly -z NoSC_f_SB
```

`NoSC_f_SB` is frozen there because without the sideband nothing constrains it.

## Notes

- **Asimov fits (steps 4–6):** these fits use the Asimov dataset (`-t -1`) generated at `NoSC_f = <f>` (default 0, the SM spin correlation), with `r` frozen to 1. The expected significance is `sqrt(2ΔNLL)` between the best fit and `NoSC_f = 1` (no spin correlation). `NoSC_f_SB` floats (profiled) unless frozen with `-z`; in the impacts it appears as an unconstrained parameter.
- **Unblinded sideband and Asimov:** `-t -1` and toys replace the data in every bin, so the sideband data only enter through step 8 and the `-r` mode.
- **Pull study (step 7):** the toys are generated at each injected `NoSC_f` and fitted with `FitDiagnostics`. Only fits with `fit_status == 0` and a positive error are used for the pulls.
- **Run time:** step 7 dominates, with 5 × 1000 toy fits. Running `-s 3,4,5,6` first gives the quick results.
- **Unblinding:** produce the input with `--unblind`. Steps 4–7 still use Asimov or toy data as written in the `run_*` scripts; an observed fit needs those scripts adapted (drop `-t`).