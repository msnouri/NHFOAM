#!/bin/bash
# Regenerate the figures of doc/figures (README and doc/report) from the
# validation runs.  The run directories below are those of the author's
# machine: set RUNS, CMP, MA, LAB and NHW to your own copies.
#
#   RUNS : NHFOAM runs (interface layout: $RUNS_IF, cell layout: $RUNS_CELL)
#   CMP  : NHWAVE and REEF3D::NHFLOW runs (other_models.py)
#   MA   : runs of the Ma et al. (2012) tests (ma2012.py)
#   LAB  : fengyanshi/BENCHMARK_FUNWAVE
#   NHW  : JimKirby/NHWAVE (lab records of the landslide benchmark)
#   WD   : wetting-and-drying runs (wetdry.py: $WD/final; NHWAVE runs of the
#          dam break $WD/db/nw_db, the run-up $WD/runup/nw_ru028[f] and Ting
#          & Kirby $WD/tk/nw_tk; Ting & Kirby with NHFOAM in $WD/tk)
#   BP4  : NTHMP benchmark 4 (single wave on a simple beach): profs and
#          Lab_runup.txt
#   TK94 : the measurements of Ting & Kirby (1994), Fig. 4, digitised
#          (x_TK, mean level, crest - mean, trough - mean; not distributed)
#   BRK  : breaking and longshore-current runs (Ting & Kirby: wetdry.py,
#          Hansen & Svendsen: the breakingSlope set-up, Visser case 4:
#          longshore.py; NHWAVE run of Visser case 4 in $BRK/nw_visser)
#   KW   : Ting & Kirby with the k-omega model (wetdry.tingkirby, rans=...)
#   WM   : wave-input tests (wavemaker.py)
#   UN   : unstructured meshes (unstructured.py: strip, strip_ref, cyl)
#   BAR2 : submerged bar with the boundary wavemaker (make_case.bar_case)
#   LS   : the landslide with its beach (make_case.enet_grilli_case)
#   CI   : the conical island (conical_island.py <dir>: nf_A_05 ... nw_C_10)
#   TS   : measured records on a flat tank (timeseries_input.py:
#          ts_<exact|eta|etaC|paddle>_<10|30>)
#   CB   : the composite beach (composite_beach.py: nf_<A|B|C>_<gauge4|
#          paddle|solitary>, nw_<A|B|C>)
#   MV   : the Monai valley (monai_valley.py <dir>: nf_14, nf_28, nw_28)
#          and its refined meshes (monai_refined.py <dir>: nr_07, nr_035)
#   FL   : the flume tests of swash_flumes.py (python3 swash_flumes.py in
#          the directory, ./Allrun in each case, then
#          python3 swash_flumes.py finish <case> ...)
#   SW   : the cases of SWASH (swash_tutorials.py <dir>: nf_t1, nf_t3,
#          nf_t3_L5, nf_t4; wetdry.tingkirby with nz = 2, 3, 5: tk_L2,
#          tk_L3, tk_L5)
set -e
cd "$(dirname "$0")"
RUNS_IF=${RUNS_IF:-/home/claude/runs_if}
RUNS_CELL=${RUNS_CELL:-/home/claude/runs}
CMP=${CMP:-/home/claude/runs_cmp}
MA=${MA:-/home/claude/runs_ma}
LAB=${LAB:-/home/claude/ext/BENCHMARK_FUNWAVE}
NHW=${NHW:-/home/claude/ext/nhw_forks/NHWAVE_NHWAVE}
WD=${WD:-/home/claude/runs_wd}
BP4=${BP4:-/home/claude/ext/nthmp/nthmp-benchmark-problems/BP04-JosephZ-Single_wave_on_simple_beach}
TK94=${TK94:-/home/claude/ext/tk94/dfdm/examples/tingkirby94_spillingwaves/exp/tk94_fig4_spilling.dat}
BRK=${BRK:-/home/claude/runs_brk}
KW=${KW:-/home/claude/runs_kw}
WM=${WM:-/home/claude/runs_wm}
UN=${UN:-/home/claude/runs_un}
BAR2=${BAR2:-/home/claude/runs_bar2}
LS=${LS:-/home/claude/runs_ls}
CI=${CI:-/home/claude/runs_ci}
TS=${TS:-/home/claude/runs_ts}
CB=${CB:-/home/claude/runs_cb}
MV=${MV:-/home/claude/runs_mv}
SW=${SW:-/home/claude/runs_sw}
FL=${FL:-/home/claude/runs_fl}      # swash_flumes.py <dir>, then finish
OUT=${OUT:-../doc/figures}
mkdir -p "$OUT"

# Basic checks
python3 plot_basin.py $RUNS_IF/ibasin $OUT/circular_basin_3d.png
python3 plot_solitary.py $RUNS_IF/isol $OUT/solitary_wave.png

# Dispersion and layers
python3 plot_dispersion.py $RUNS_IF/disp2/dispersion.csv $OUT/dispersion_vs_layers.png \
    "Linear dispersion (interface pressure): standing waves, 64 cells per wavelength"
python3 plot_grading.py $RUNS_IF/grading/grading.csv $OUT/layer_grading.png \
    "Standing waves, interface pressure: uniform vs surface-refined \$\\sigma\$-layers"
python3 plot_dispersion_models.py $RUNS_IF/disp2/dispersion.csv $CMP/disp_nw \
    $OUT/dispersion_models.png $RUNS_CELL/dispersion.csv

# Convection
python3 plot_flume.py 1.01 $OUT/flume_convection.png \
    $RUNS_IF/flume/iflume_f20:"Gauss linearUpwind grad(U)" \
    $RUNS_IF/flume/iflume_lust:"Gauss LUST grad(U)" \
    $RUNS_IF/flume/iflume_llv:"Gauss limitedLinearV 1" \
    $RUNS_IF/flume/iflume_cdlin:"Gauss linear (central)"

# Submerged bar, 10 layers, all models over the same window
# (NHWAVE and REEF3D::NHFLOW: 50 s runs in case A, 65 s runs in case C)
for c in A C; do
    opt=""; other=""
    [ $c = C ] && { opt="--caseC"; other=65; }
    python3 plot_bar.py $opt --tend 50 $LAB/car_luth_AC/lab_data/Case$c $OUT/bar_models_$c.png \
        $RUNS_IF/ibar${c}_L10:NHFOAM \
        $RUNS_CELL/bar${c}_l65:"NHFOAM, cell-centred pressure" \
        nhwave:$CMP/nw_bar${c}$other:NHWAVE \
        reef3d:$CMP/r3_bar${c}$other:"REEF3D::NHFLOW"
done

# Seabed motion
python3 plot_uplift.py $RUNS_IF/iuplift $OUT/bottom_uplift.png
python3 plot_enet_grilli.py $NHW/examples/landslide_benchmarks/BM2_enet_grilli/d61 \
    $OUT/landslide_models.png \
    $RUNS_IF/ieg_llv2:NHFOAM \
    $RUNS_CELL/eg_llv:"NHFOAM, cell-centred pressure" \
    nhwave:$CMP/nw_eg:NHWAVE

# Breaking
python3 plot_hansen_svendsen.py $LAB/car_hansen_svendsen/postprocessing/ht_setup_061071.txt 1.667 \
    $OUT/hansen_svendsen_models.png \
    $RUNS_IF/ihs061_or:NHFOAM \
    $RUNS_CELL/hs061:"NHFOAM, cell-centred pressure" \
    reef3d:$CMP/r3_hs:"REEF3D::NHFLOW"

# Ma et al. (2012) tests against NHWAVE
python3 plot_ma2012_basin.py $MA/basin $OUT/ma2012_basin.png nfe
python3 plot_ma2012_solitary.py --old $MA/solitary/nf_sol $MA/solitary/nf_sol_ext_flt \
    $MA/solitary/nw_sol $OUT/ma2012_solitary.png 3
python3 plot_bar.py --tend 40 --title 'Submerged bar, case A ($H = 2$ cm, $T = 2.02$ s), 3 layers' \
    $LAB/car_luth_AC/lab_data/CaseA $OUT/ma2012_bar.png \
    $MA/bar/nf_bar_L3_ext_flt:NHFOAM nhwave:$MA/bar/nw_bar_L3:NHWAVE \
    $MA/bar/nf_bar_L3:"NHFOAM, first order in time"
python3 plot_enet_grilli.py $NHW/examples/landslide_benchmarks/BM2_enet_grilli/d61 \
    $OUT/ma2012_landslide.png \
    $MA/landslide/nf_eg_ext_flt:NHFOAM nhwave:$CMP/nw_eg:NHWAVE \
    $RUNS_IF/ieg_llv2:"NHFOAM before the fixes"
python3 plot_ma2012_berkhoff.py $NHW/examples/berkhoff/postprocessing $OUT/ma2012_berkhoff.png \
    $MA/berkhoff/nf_berk:"NHFOAM@32.25" nhwave:$MA/berkhoff/nw_berk:NHWAVE

# Wetting and drying (report section 6, README 6.6)
python3 plot_wetdry.py thacker $WD/final/thacker $OUT/wd_thacker.png
python3 plot_wetdry.py dambreak $OUT/wd_dambreak.png $WD/final/db:NHFOAM \
    $WD/final/db_plain:"NHFOAM, centred face depth" nhwave:$WD/db/nw_db:NHWAVE
python3 plot_runup.py $BP4/profs $BP4/Lab_runup.txt $OUT/wd_runup.png 0.0588 \
    $WD/final/ru:NHFOAM $WD/final/ru_plain:"NHFOAM, centred face depth" \
    nhwave:$WD/runup/nw_ru028:NHWAVE
python3 plot_runup.py $BP4/profs $BP4/Lab_runup.txt /tmp/wd_runup_all.png 0.0588 \
    $WD/final/ru:NHFOAM $WD/final/ru_upw:"NHFOAM, upwind face depth" \
    $WD/final/ru_plain:"NHFOAM, centred face depth" \
    $WD/final/ru_cd:"NHFOAM, \$C_d = 0.006\$" nhwave:$WD/runup/nw_ru028f:NHWAVE
cp /tmp/wd_runup_all_shoreline.png $OUT/wd_runup_shoreline.png
cp /tmp/wd_runup_all_shoreline.pdf $OUT/wd_runup_shoreline.pdf
python3 plot_tingkirby.py $TK94 $OUT/tk_spilling.png $WD/tk/tk_nf:NHFOAM \
    $WD/tk/tk_b01:"NHFOAM, \$\\beta = 0.1\$" nhwave:$WD/tk/nw_tk:NHWAVE

# Breaking with a breaking age and eddy viscosity; longshore current
TK5=${TK94%/*}/tk94_fig5_undertow_spilling.dat
python3 plot_tingkirby.py $TK94 $OUT/tk_breaking.png \
    $BRK/tk_hfa3:"NHFOAM, HFA" $BRK/tk_hybh3:"NHFOAM, HFA + eddy viscosity" \
    $BRK/tk_hyb3:"NHFOAM, HFA + eddy viscosity, vertical mixing" \
    nhwave:$WD/tk/nw_tk:NHWAVE
python3 plot_undertow.py $TK5 $OUT/tk_undertow.png \
    $BRK/tk_hfa3:"NHFOAM, HFA" $BRK/tk_hybh3:"NHFOAM, HFA + eddy viscosity" \
    $BRK/tk_hyb3:"NHFOAM, HFA + eddy viscosity, vertical mixing" \
    nhwave:$WD/tk/nw_tk:NHWAVE
python3 plot_hansen_svendsen.py $LAB/car_hansen_svendsen/postprocessing/ht_setup_061071.txt 1.667 \
    $OUT/hs_breaking.png \
    $RUNS_IF/ihs061_or:"NHFOAM, HFA" $BRK/hs_hyb3:"NHFOAM, HFA + eddy viscosity"
python3 plot_longshore.py $OUT/longshore.png --snapshot $BRK/ls_hybh \
    $BRK/ls_hybh:"NHFOAM, HFA + eddy viscosity" \
    $BRK/ls_hyb:"NHFOAM, ... with vertical mixing" $BRK/ls_hfa:"NHFOAM, HFA" \
    nhwave:$BRK/nw_visser:NHWAVE

# Wave input: boundary wavemaker, absorption, return current, irregular waves
python3 plot_wavemaker.py $WM $OUT
python3 bar_longwaves.py 1.01 $RUNS_IF/ibarC_L10:"zone" $BAR2/barC_zone_rc:"zone, return current" \
    $BAR2/barC_bc:"boundary wavemaker" nhwave:$CMP/nw_barC65:NHWAVE reef3d:$CMP/r3_barC65:REEF3D
for t in 45 50 55 60 65; do
    python3 plot_bar.py --caseC --tend $t $LAB/car_luth_AC/lab_data/CaseC /tmp/bar_bc_$t.png \
        $RUNS_IF/ibarC_L10:"zone" $BAR2/barC_zone_rc:"zone, return current" \
        $BAR2/barC_bc:"boundary wavemaker" | tail -1
done
python3 plot_bar.py --caseC --tend 65 $LAB/car_luth_AC/lab_data/CaseC $OUT/bar_bc_C.png \
    $RUNS_IF/ibarC_L10:"NHFOAM, zone without return current" \
    $BAR2/barC_zone_rc:"NHFOAM, zone with return current" \
    $BAR2/barC_bc:"NHFOAM, boundary wavemaker"

# Unstructured meshes
python3 plot_unstructured.py runup $OUT/unstructured_runup.png $WD/final/ru \
    $BP4/Lab_runup.txt $BP4/profs $UN/strip:"triangles, 2 cm" \
    $UN/strip_ref:"triangles, 3 cm to 1.5 cm"
python3 plot_unstructured.py cylinder $OUT/cylinder_diffraction.png $UN/cyl

# Landslide with its beach
python3 plot_enet_grilli.py $NHW/examples/landslide_benchmarks/BM2_enet_grilli/d61 \
    $OUT/landslide_beach.png $LS/eg_beach:"NHFOAM, beach" \
    $MA/landslide/nf_eg_ext_flt:"NHFOAM, wall at 0.2 m" nhwave:$CMP/nw_eg:NHWAVE

# Ting & Kirby with the stabilised k-omega model
TK7=${TK94%/*}/tk94_fig7_tke_spilling.dat
python3 plot_tingkirby.py $TK94 $OUT/tk_komega.png \
    $BRK/tk_hybh3:"NHFOAM, HFA + eddy viscosity (10 layers)" \
    $KW/tk_kw20:"NHFOAM, \$k\$--\$\\omega\$ (20 layers)" \
    $KW/tk_kwhfa10:"NHFOAM, HFA + \$k\$--\$\\omega\$ (10 layers)" nhwave:$WD/tk/nw_tk:NHWAVE
python3 plot_undertow.py $TK5 $OUT/tk_komega_undertow.png \
    $BRK/tk_hybh3:"HFA + eddy viscosity" $KW/tk_kw20:"\$k\$--\$\\omega\$, 20 layers" \
    $KW/tk_kwhfa10:"HFA + \$k\$--\$\\omega\$" nhwave:$WD/tk/nw_tk:NHWAVE
python3 plot_tke.py $TK7 $OUT/tk_komega_tke.png $KW/tk_kw20:"\$k\$--\$\\omega\$, 20 layers" \
    $KW/tk_kwl0:"\$\\lambda_2 = 0\$, 20 layers" $KW/tk_kwhfa10:"HFA + \$k\$--\$\\omega\$, 10 layers"

# Solitary waves on a conical island (NTHMP benchmark 6)
CIR=()
for c in A B C; do
    CIR+=("$c:nhfoam:$CI/nf_${c}_05:0.05:NHFOAM, 5 cm"
          "$c:nhfoam:$CI/nf_${c}_10:0.1:NHFOAM, 10 cm"
          "$c:nhwave:$CI/nw_${c}_10:0.1:NHWAVE, 10 cm")
done
python3 plot_conical_island.py $OUT/conical_island_gauges.png \
    $OUT/conical_island_runup.png "${CIR[@]}"

# Measured records (time-series input) and the composite beach (NTHMP
# benchmark 5)
python3 plot_timeseries_input.py $OUT/timeseries_input.png $TS
python3 plot_composite_beach.py $OUT/composite_beach_gauges.png $CB

# Run-up onto a complex 3D beach, the Monai valley (NTHMP benchmark 7)
python3 plot_monai_valley.py $OUT/monai_valley $MV/nf_14:"NHFOAM, 1.4 cm" \
    $MV/nf_28:"NHFOAM, 2.8 cm" $MV/nw_28:"NHWAVE, 2.8 cm"

# The Monai valley on a mesh refined around the valley
python3 plot_monai_refined.py $OUT/monai_valley_refined $MV/nr_07 \
    $MV/nf_28:"uniform 2.8 cm" $MV/nf_14:"uniform 1.4 cm" \
    $MV/nr_07:"refined, 0.7 cm in the valley" \
    $MV/nr_035:"refined, 0.35 cm at the head"

# The cases of SWASH: tutorials 1-3, and Ting & Kirby with few layers
python3 plot_swash_tutorials.py $OUT/swash_tutorials.png \
    $SW/nf_t1:'tutorials 1--2: $T_p = 10$ s, 1 layer' \
    $SW/nf_t3:'tutorial 3: $T_p = 5$ s, 2 layers' $SW/nf_t3_L5:'tutorial 3 with 5 layers'
python3 plot_swash_oblique.py $OUT/swash_oblique.png $SW/nf_t4
python3 plot_tingkirby.py $TK94 $OUT/swash_tk_layers.png $SW/tk_L2:"NHFOAM, HFA, 2 layers" \
    $SW/tk_L3:"3 layers" $SW/tk_L5:"5 layers" $BRK/tk_hfa3:"10 layers"

# The flume tests of Zijlema et al. (2011) with the measurements read from
# its figures (digitize_zijlema2011.py <paper.pdf> $ZIJLEMA2011_DATA), and
# Ting & Kirby with the whole-wave breaking set (tk_L<n>_wv: tk_L<n> with
# model hybrid; persistence wave; viscosity depth;)
python3 plot_swash_flumes.py bj $OUT/swash_bj78.png $FL
python3 plot_swash_flumes.py boers $OUT/swash_boers.png $FL
python3 plot_tingkirby.py $TK94 $OUT/swash_tk_wave.png $SW/tk_L3:"NHFOAM, 3 layers, front only" \
    $SW/tk_L2_wv:"NHFOAM, 2 layers, whole wave + mixing length" \
    $SW/tk_L3_wv:"NHFOAM, 3 layers, whole wave + mixing length" \
    $SW/tk_L5_wv:"NHFOAM, 5 layers, whole wave + mixing length"
# the foreshore of the Petten sea defence (p104_*, p251_* of swash_flumes.py)
python3 plot_swash_petten.py $OUT/swash_petten.png $OUT/swash_petten_spectra.png $FL
# the same tests with the present default set (README 6.41): swash_flumes.petten(
# case, test, nz=2, brk="default") and the same with open_at=-60.0, as
# p<test>_L2_def and p<test>_L2_def_open in $FL (summary.txt and ok as the
# queue of $FL writes them)
python3 plot_swash_petten.py $OUT/rerun_petten.png /tmp/rerun_petten_spectra.png $FL \
    L2_wv:"rules before, dike" L2_def:"present default, dike" \
    L2_wv_open:"rules before, no structure (1.04)" \
    L2_wvl_open:"rules before, no structure (2.51)" \
    L2_def_open:"present default, no structure"
# the longshore current with the present default (README 6.41): ls_def_bl =
# longshore.visser(brk_model="hybrid", film=0.005, brk_extra="", conv=blended)
# with the breaking dictionary reduced to "model hybrid;"
python3 plot_longshore.py $OUT/rerun_longshore.png ${RR:-/home/claude/runs_rr}/ls_def_bl:"NHFOAM, present default" \
    nhwave:$BRK/nw_visser:NHWAVE
# second-order generation (second_order.py build <dir>; runs b1b_L2_wv_so,
# p104_L2_wv_so of swash_flumes.py)
python3 second_order.py plot $OUT/second_order.png ${SO:-/home/claude/runs_so}
python3 plot_swash_flumes.py boers $OUT/second_order_boers.png $FL \
    L2_wv:"NHFOAM, 2 layers, linear generation" \
    L2_wv_so:"NHFOAM, 2 layers, second-order generation"
# the loss of irregular waves on the way (README 6.18): irregular_loss.py
# build <dir>, and SWASH's tutorial 3 with the TVD scheme, with the blended
# one (swash_tutorials.nhfoam_beach(Tp=5, nz=2, endTime=900, tStat=300,
# conv="Gauss localBlended filteredLinear2V 0.2 0 limitedLinearV 1")) and
# the latter with dt = 0.025 and with ddt nhCrankNicolson 1 1 (README 6.40)
python3 irregular_loss.py plot $OUT/irregular_loss.png ${LO:-/home/claude/runs_lo} \
    $SW/nf_t3 $SW/nf_t3_bl $SW/nf_t3_bl_dt $SW/nf_t3_bl_cn
# waves on a current, the submerged island (README 5.14, 6.22): wave_current.py build <dir>
python3 wave_current.py plot ${WC:-/home/claude/runs_wc} $OUT/wave_current.png
python3 wave_current.py island ${WC:-/home/claude/runs_wc}/island \
    ${NHWAVE:-/home/claude/ext/NHWAVE_tree}/examples/current_benchmarks/Steady_flow_over_submerged_obstacle/vel_comp \
    $OUT/current_island.png
# sediment tests (README 5.15): sediment.py build <dir>
python3 sediment.py check ${SED:-/home/claude/runs_sed} $OUT/sediment_tests.png
# waves blocked by a current (README 6.25): digitize_chawla2002.py <pdf> <dir>, wave_blocking.py build <dir>
python3 wave_blocking.py check ${CK:-/home/claude/runs_ck} $OUT/wave_blocking.png
# trailing waves of the landslide (README 6.29): slide_theory.py build
# <dir>; $SL/eg holds enet_grilli_case(L=7, sponge=2, nLayers=3|5|10) as
# n3, brk, n10; the lab file is d61g1234.txt of the NTHMP benchmark
SL=${SL:-/home/claude/runs_sl}
python3 slide_theory.py plot $OUT/slide_theory.png $SL/flat $SL/nw
python3 landslide_tail.py ${EG07:-/home/claude/ext/nthmp/nthmp-benchmark-problems/BP03-StephanG-Saucer_landslide}/d61g1234.txt \
    $OUT/landslide_tail.png $SL/eg/n3:"NHFOAM, 3 layers" $SL/eg/brk:"NHFOAM, 5 layers" \
    $SL/eg/n10:"NHFOAM, 10 layers" $CMP/nw_eg:"NHWAVE, 3 layers" $SL/nw3d/K5:"NHWAVE, 5 layers"
# the landslide with the gauges interpolated, against NHWAVE at two
# resolutions (README 6.50): landslide_resolution.py build $GI, and
# landslide_resolution.py nhwave <BM2 example> $GI/nw, each run there
GI=${GI:-/home/claude/runs_gi}
python3 landslide_resolution.py plot $GI $GI/nw \
    ${EG07:-/home/claude/ext/nthmp/nthmp-benchmark-problems/BP03-StephanG-Saucer_landslide} \
    $OUT/landslide_resolution.png

# A bed motion read from files (README 6.51): bed_file.py build $BF, each
# run there with its Allrun
BF=${BF:-/home/claude/runs_bf}
python3 bed_file.py plot $BF $OUT/bed_file.png
# two scalars (README 5.16, 6.28): two_scalars.py build <dir>; the last
# argument is the salinity-only run of stratified.py
python3 two_scalars.py check ${TS:-/home/claude/runs_ts} $OUT/two_scalars.png
python3 two_scalars.py channel $OUT/two_scalars_channel.png ${TS:-/home/claude/runs_ts}/channel 350 \
    ${STRAT:-/home/claude/runs_strat}/channel
# where the breaking region starts (README 6.27): $BE holds runs of
# wetdry.tingkirby(nz=n, brk_model="hybrid", brk_defaults=True) as m_L<n>
# (alpha and beta removed from the dictionary) and with
# brk_extra="\n    newWave     no;" as old_L3 and o_L10, with their logs
BE=${BE:-/home/claude/runs_b1}
python3 breaking_edge.py $TK94 $OUT/breaking_edge.png $BE/old_L3 $BE/m_L3 \
    $BE/old_L3:"3 layers, rules before" $BE/o_L10:"10 layers, rules before" \
    $BE/m_L2:"2 layers" $BE/m_L3:"3 layers" $BE/m_L5:"5 layers" $BE/m_L10:"10 layers"
# short-crested waves in a basin (README 6.26): directional.py build <dir>, then every <dir>/*/Allrun
for t in spread cross shoal; do python3 directional.py plot $OUT/directional_$t.png ${DIR:-/home/claude/runs_dir} $t; done
# the spectral cases N1 and B1 behind the shoal (directional.py build <dir> shoalvb,
# which also builds shoalc_N1 and shoalc_B1 with nhCrankNicolson, README 6.40;
# measured transects in $DATA of directional.py, read from Nwogu & Demirbilek 2001)
python3 directional.py plot $OUT/directional_shoal_spectra.png ${VB:-/home/claude/runs_vb} shoalvb
# Ting & Kirby's beach on the measured bed and Hansen & Svendsen's beach
# (README 6.31).  $BD holds wetdry.tingkirby(case, nz, alpha, brk_model=
# "hybrid", brk_defaults=True, averaging=40) as n_L<nz>_a<alpha> (n_L10_kw,
# n_L5_kw: rans={} with Cd=0; n_L10_f003: brk_extra "verticalMixing 0.03")
# and make_case.hansen_svendsen_case(case, nLayers, theory="streamFunction",
# brk_text="model hybrid; alpha ...;") as hs_sf_L<nz>_a<alpha>; the runs of
# the bed before are those of 6.27 ($BE/m_L3, $BE/hs_a50)
BD=${BD:-/home/claude/runs_bd}
HS=${HS:-$LAB/car_hansen_svendsen/postprocessing/ht_setup_061071.txt}
python3 tk_bed.py $TK94 $HS $OUT/tk_bed.png \
    tk:$BE/m_L3:"bed from \$x = 0\$, \$\\alpha = 0.5\$, 3 layers (before)" \
    tk:$BD/n_L2_a5:"measured bed, \$\\alpha = 0.5\$, 2 layers" \
    tk:$BD/n_L3_a6:"measured bed, \$\\alpha = 0.6\$, 3 layers" \
    tk:$BD/n_L10_a6:"measured bed, \$\\alpha = 0.6\$, 10 layers" \
    hs:$BE/hs_a50:"\$\\alpha = 0.5\$, linear waves, 10 layers (before)" \
    hs:$BD/hs_sf_L2_a5:"\$\\alpha = 0.5\$, 2 layers" \
    hs:$BD/hs_sf_L3_a6:"\$\\alpha = 0.6\$, 3 layers" \
    hs:$BD/hs_sf_L10_a6:"\$\\alpha = 0.6\$, 10 layers"
python3 plot_undertow.py $TK5 $OUT/tk_undertow_bed.png $BD/n_L10_a6:"default, 10 layers" \
    $BD/n_L10_kw:"default with \$k\$--\$\\omega\$, 10 layers" \
    $BD/n_L5_kw:"default with \$k\$--\$\\omega\$, 5 layers" \
    $BD/n_L10_f003:"\\texttt{verticalMixing 0.03}, 10 layers"
# the undertow with the grown vertical viscosity and the roller stress
# (README 6.32): runs of diag.build(case, nz, alpha=0.6 (0.5 with two
# layers), brk_extra="\n    verticalViscosity 0.01;\n    rollerStress 1;")
# with averaging { timeStart 40; fields (nuBreakingV); }: p_L<nz>_M01R1;
# p_L5_M01 without the roller; n_L10_kw as above
python3 tk_roller.py $TK94 $TK7 $OUT/tk_roller.png \
    "H:$BD/n_L10_a6:default, 10 layers" \
    "H:$BD/n_L10_kw:\$k\$--\$\\omega\$, 10 layers" \
    "H:$BD/p_L10_M01R1:mixing and roller, 10 layers" \
    "H:$BD/p_L3_M01R1:mixing and roller, 3 layers" \
    "k:$BD/n_L10_kw:\$k\$--\$\\omega\$, 10 layers" \
    "nu:$BD/n_L10_kw:nutMean:\$k\$--\$\\omega\$, 10 layers" \
    "nu:$BD/p_L10_M01R1:nuBreakingVMean:mixing and roller, 10 layers" \
    "nu:$BD/p_L3_M01R1:nuBreakingVMean:mixing and roller, 3 layers"
python3 plot_undertow.py $TK5 $OUT/tk_undertow_roller.png \
    "$BD/n_L10_a6:default, 10 layers" \
    "$BD/p_L5_M01:vertical viscosity alone, 5 layers" \
    "$BD/p_L3_M01R1:mixing and roller, 3 layers" \
    "$BD/p_L10_M01R1:mixing and roller, 10 layers"
# the open points of the surf zone (README 6.33): $SZ holds the runs of
# diag.build as $BD does, c_L<nz>_dx125 with dx=0.0125, and r_L<nz>_h1 with
# brk_extra "hydrostaticRamp 1" (a test build of the solver, not in it)
SZ=${SZ:-/home/claude/runs_sz}
python3 tk_open.py $TK94 $OUT/tk_open.png \
    "a:$BD/n_L1_a5:1 layer" "a:$BD/n_L3_a6:3 layers" "a:$BD/n_L10_a6:10 layers" \
    "b:$BD/n_L3_a6:3 layers, \$\\Delta x = 2.5\$ cm" "b:$SZ/c_L3_dx125|--:3 layers, \$\\Delta x = 1.25\$ cm" \
    "b:$BD/n_L5_a6:5 layers, \$\\Delta x = 2.5\$ cm" "b:$SZ/c_L5_dx125|--:5 layers, \$\\Delta x = 1.25\$ cm" \
    "c:$BD/n_L3_a6:3 layers" "c:$SZ/r_L3_h1|--:3 layers, front grown over \$\\sqrt{D/g}\$" \
    "c:$BD/n_L5_a6:5 layers" "c:$SZ/r_L5_h1|--:5 layers, front grown over \$\\sqrt{D/g}\$"
# the mass flux of the roller (README 6.34): $SZ/q_L<nz> are the runs of
# diag.build as p_L<nz>_M01R1 with brk_extra "rollerFlux 0.9" added
python3 plot_undertow.py $TK5 $OUT/tk_undertow_rollerflux.png \
    "$BD/n_L10_a6:default, 10 layers" \
    "$BD/p_L3_M01R1:mixing and roller stress, 3 layers" \
    "$SZ/q_L3:with the roller flux, 3 layers" \
    "$SZ/q_L10:with the roller flux, 10 layers"
# the momentum flux of the roller (README 6.36): $RM/f_L3 and f2_L3 are q_L3
# with brk_extra "rollerMomentum 1" and "rollerMomentum 2", $RM/mm_L3 with
# "rollerMomentum 1; rollerMomentumForm mean"
RM=${RM:-/home/claude/runs_rm}
python3 plot_undertow.py $TK5 $OUT/tk_undertow_rollermomentum.png \
    "$SZ/q_L3:roller flux, 3 layers (6.34)" \
    "$RM/f_L3:with the roller momentum" \
    "$RM/f2_L3:twice the roller momentum" \
    "$RM/mm_L3:Svendsen's \$\\rho c^2 A/L\$"
# tsunami over a dune on a sand bed (README 6.30): yoshii_flume.py build
# <dir>/<case>_p <case> movable damping=yes hindered=yes pickupHeight=2
# dt=0.008 maxCo=0.6, and <dir>/C2_fixA C2 fixed dt=0.008 maxCo=0.6
YO=${YO:-/home/claude/runs_yo}; YOCASES=${YOCASES:-"C2 C3 C7 C8 C11 C13"}
python3 yoshii_flume.py plot $OUT/yoshii_bed.png $(for c in $YOCASES; do echo $YO/${c}_p:NHFOAM; done)
python3 yoshii_flume.py hydro $OUT/yoshii_hydro.png $YO/C2_fixA
# van Rijn's flume experiments (README 6.24): van_rijn.py build <dir>
python3 van_rijn.py check ${VR:-/home/claude/runs_vr} $OUT/sediment_van_rijn.png
# nesting in FUNWAVE-TVD (README 6.23): nesting.py mk <dir>, nesting.py hilo <dir>/hilo
python3 nesting.py mkcheck ${NEST:-/home/claude/runs_nest} $OUT/nesting_mase_kirby.png
python3 nesting.py hilocheck ${NEST:-/home/claude/runs_nest}/hilo $OUT/nesting_hilo.png
# stratified flows (README 5.13, 6.21): stratified.py build <dir>
python3 stratified.py check ${STRAT:-/home/claude/runs_strat} $OUT/stratified.png
python3 stratified.py channel $OUT/stratified_channel.png ${STRAT:-/home/claude/runs_strat}/channel 350
# the laboratory tests of Ma et al. (2013, 2014) (README 6.20): the data
# from digitize_ma2013_2014.py <2013.pdf> <2014.pdf> $MA_DATA, the runs
# from ma_lab.py build <dir>
python3 ma_lab.py plot_vegetation $OUT/ma_vegetation.png ${MA:-/home/claude/runs_ma2}
python3 ma_lab.py plot_porous $OUT/ma_porous.png ${MA:-/home/claude/runs_ma2}
# vegetation and porous structures (README 5.12): resistance.py build <dir>
python3 resistance.py check ${RES:-/home/claude/runs_res} $OUT/resistance.png
# discharge and forces (README 5.11): structures.py build <dir>; the
# cylinder of 5.8 has the force in postProcessing/forces
python3 structures.py check ${ST:-/home/claude/runs_st} $OUT/structures.png
python3 unstructured.py force ${CYL:-/home/claude/runs_cyl/cylf}
# run-up and overtopping of the Petten dike (README 6.19): petten_dike.py
# build <dir>; the two last arguments are the runs without a structure
python3 petten_dike.py plot $OUT/petten_dike.png ${OT:-/home/claude/runs_ot} \
    $FL/p104_L2_wv_open $FL/p251_L2_wvl_open
# the same with the present default breaking set (README 6.41): petten_dike.py build <dir>
python3 petten_dike.py plot $OUT/rerun_petten_dike.png ${RR:-/home/claude/runs_rr}/dike \
    $FL/p104_L2_def_open $FL/p251_L2_def_open
# the default breaking set (README 6.17).  $DF holds: tkd_L<n> =
# wetdry.tingkirby(nz=n, brk_model="hybrid", brk_defaults=True), n = 10 with
# averaging from 40 s; lsd = longshore.visser(brk_model="hybrid", film=0.005,
# brk_extra with persistence wave, viscosity depth, nuLimit 1); t4d =
# swash_tutorials.nhfoam_oblique(brk_model="hybrid", endTime=1500) with the
# breaking dictionary reduced to "model hybrid;"; and the flume runs of
# swash_flumes.py with the set wave_visc_limit (two layers) and alpha 0.4
# (one layer) as b<..>_L1_def, b<..>_L2_def beside the runs b<..>_L1 of $FL
DF=${DF:-/home/claude/runs_d}
python3 plot_tingkirby.py $TK94 $OUT/default_tk.png \
    $BRK/tk_hybh3:"front + Kennedy et al., 10 layers (earlier set)" \
    $DF/tkd_L2:"default, 2 layers" $DF/tkd_L3:"default, 3 layers" \
    $DF/tkd_L5:"default, 5 layers" $DF/tkd_L10:"default, 10 layers"
python3 plot_undertow.py $TK5 $OUT/default_undertow.png $BRK/tk_hfa3:"NHFOAM, front only" \
    $BRK/tk_hybh3:"NHFOAM, front + Kennedy et al. (earlier set)" \
    $DF/tkd_L10:"NHFOAM, default" nhwave:$WD/tk/nw_tk:NHWAVE
python3 plot_longshore.py $OUT/default_longshore.png --snapshot $DF/lsd \
    $BRK/ls_hybh:"NHFOAM, front + Kennedy et al. (earlier set)" \
    $BRK/ls_hfa:"NHFOAM, front only" $DF/lsd:"NHFOAM, default" nhwave:$BRK/nw_visser:NHWAVE
python3 plot_swash_oblique.py $OUT/default_oblique.png $DF/t4d
# tutorial 4 with the present default (README 6.41): t4_def, built as t4d
python3 plot_swash_oblique.py $OUT/rerun_oblique.png ${RR:-/home/claude/runs_rr}/t4_def
python3 plot_swash_flumes.py bj $OUT/default_bj78.png $DF L1:"NHFOAM, 1 layer, front only" \
    L1_def:"NHFOAM, 1 layer, default" L2_def:"NHFOAM, 2 layers, default"
python3 plot_swash_flumes.py boers $OUT/default_boers.png $DF L1:"NHFOAM, 1 layer, front only" \
    L1_def:"NHFOAM, 1 layer, default" \
    L2_def:"NHFOAM, 2 layers, default, second-order generation"
# test B of Haller et al. (2002) (haller.py <dir>; <dir>/haller_B/Allrun)
python3 plot_haller.py $OUT/swash_haller.png $OUT/swash_haller_currents.png ${HA:-/home/claude/runs_h}/haller_B
# the same with the present default (README 6.41): haller.nhfoam(case, endTime=1000.0, brk="default")
python3 plot_haller.py $OUT/rerun_haller.png $OUT/rerun_haller_currents.png \
    ${RR:-/home/claude/runs_rr}/haller_B "NHFOAM, present default"
# turbulence of stems and stones (README 6.35): canopy.py build $CAN,
# lara_block.py build $LARA/rans (turbulence=True), breakwater.py build $BW;
# measurements and NHWAVE curves read from Ma et al. (2013, 2014) by
# digitize_ma2013_2014.py into $DMA
DMA=${DMA:-/home/claude/data_ma}
python3 canopy.py plot $OUT/canopy_channel.png ${CAN:-/home/claude/runs_can} $DMA
python3 lara_block.py plot $OUT/lara_block.png ${LARA:-/home/claude/runs_lara}/rans $DMA
python3 breakwater.py plot $OUT/breakwater_breaking.png ${BW:-/home/claude/runs_bw}
# the roller fluxes with random waves (README 6.37): okayasu1992.py build
# $OK/<reg|ran>_<none|flux|mom> <regular|random> <none|flux|mom>, writeInterval
# 6000 for the restarts; Fig. 2 of Okayasu & Katayama (1992) read into $OKL
OK=${OK:-/home/claude/runs_ok}
python3 okayasu1992.py plot ${OKL:-/home/claude/data_ok92/fig2_undertow.csv} \
    $OUT/okayasu1992_undertow.png \
    "$OK/reg_none:no roller flux" "$OK/reg_flux:roller mass flux" \
    "$OK/reg_mom:with the roller momentum" \
    "$OK/ran_none:no roller flux" "$OK/ran_flux:roller mass flux" \
    "$OK/ran_mom:with the roller momentum"
# the onset with five and ten layers (README 6.38): wetdry.tingkirby runs on
# the measured bed with alpha 0.7 (5 layers) and 1.0 (10 layers) in $OB,
# hansen_svendsen_case(..., theory="streamFunction") with the same in $OB,
# the runs with alpha 0.6 of README 6.31 in $BD
OB=${OB:-/home/claude/runs_ob}
python3 onset_layers.py $OUT/onset_layers.png $TK94 \
    /home/claude/ext/BENCHMARK_FUNWAVE/car_hansen_svendsen/postprocessing/ht_setup_061071.txt \
    "tk:$BD/n_L3_a6:0.55-:3 layers, 0.6" "tk:$BD/n_L5_a6:#1f5fa8--:5 layers, 0.6 (before)" \
    "tk:$OB/a7_L5:#1f5fa8-:5 layers, 0.7 (now)" "tk:$BD/n_L10_a6:#e67e22--:10 layers, 0.6 (before)" \
    "tk:$OB/a10_L10:#e67e22-:10 layers, 1.0 (now)" \
    "hs:$BD/hs_sf_L3_a6:0.55-:3 layers, 0.6" "hs:$BD/hs_sf_L5_a6:#1f5fa8--:5 layers, 0.6 (before)" \
    "hs:$OB/hs_a7_L5:#1f5fa8-:5 layers, 0.7 (now)" "hs:$BD/hs_sf_L10_a6:#e67e22--:10 layers, 0.6 (before)" \
    "hs:$OB/hs_a10_L10:#e67e22-:10 layers, 1.0 (now)"
# the crest at the start of breaking (README 6.39): the runs of 6.38 (and
# the three-layer runs of 6.31 in $BD) with hydrostaticDelay 2 in $OB
# (hd_L3, hd_L5, hd_L10 on Ting & Kirby's bed, hsd_L3, hsd_L5, hsd_L10 on
# Hansen & Svendsen's)
python3 crest_front.py $OUT/crest_front.png $TK94 \
    /home/claude/ext/BENCHMARK_FUNWAVE/car_hansen_svendsen/postprocessing/ht_setup_061071.txt \
    "tk:$BD/n_L3_a6:0.55--:3 layers" "tk:$OB/hd_L3:0.35-:3 layers, delay 2" \
    "tk:$OB/a7_L5:#1f5fa8--:5 layers" "tk:$OB/hd_L5:#1f5fa8-:5 layers, delay 2" \
    "tk:$OB/a10_L10:#e67e22--:10 layers" "tk:$OB/hd_L10:#e67e22-:10 layers, delay 2" \
    "hs:$BD/hs_sf_L3_a6:0.55--:3 layers" "hs:$OB/hsd_L3:0.35-:3 layers, delay 2" \
    "hs:$OB/hs_a7_L5:#1f5fa8--:5 layers" "hs:$OB/hsd_L5:#1f5fa8-:5 layers, delay 2" \
    "hs:$OB/hs_a10_L10:#e67e22--:10 layers" "hs:$OB/hsd_L10:#e67e22-:10 layers, delay 2"
# the bed under the closure (README 6.45): bed_stress.py build $BS and
# $BS/Allrun (13 runs on Ting & Kirby's beach, two on Hansen & Svendsen's);
# bed_stress.py table $BS prints the tables
BS=${BS:-/home/claude/runs_bs}
python3 bed_stress.py plot $BS $OUT/bed_stress_tingkirby.png $OUT/bed_stress_edge.png
# the skin friction of the sediment under waves (README 6.46):
# sand_waves.py build $SAND and $SAND/Allrun (four runs on Ting & Kirby's
# beach and two of a steady current); sand_waves.py table $SAND prints the
# tables, sand_waves.py trial $SAND the weighting that was tried first
SAND=${SAND:-/home/claude/runs_sw2}
python3 sand_waves.py plot $SAND $OUT/sand_waves_skin.png
# the near-bed mixing of the waves (README 6.47): wave_mixing.py build $MIX
# and $MIX/Allrun (18 runs of a flat flume, four on Ting & Kirby's beach
# and six of van Rijn's pick-up flume); wave_mixing.py table $MIX prints
# the tables; the figure also takes the runs of 6.46 without the mixing
MIX=${MIX:-/home/claude/runs_mix}
python3 wave_mixing.py plot $MIX $OUT/wave_mixing_load.png $SAND

# suspended sand under irregular waves against measurements (README 6.48):
# wave_concentration.py build $MEAS and $MEAS/Allrun (33 runs of flat
# flumes, the flume of Lesser et al. and eight Delta Flume tests);
# wave_concentration.py table $MEAS prints the tables
MEAS=${MEAS:-/home/claude/runs_meas/c2}
python3 wave_concentration.py plot $MEAS $OUT/wave_concentration.png
# the reference concentration of van Rijn's time-averaged stress (README
# 6.49): the runs of setting c, built and run with the others
python3 wave_concentration.py plotmean $MEAS $OUT/wave_concentration_mean.png
