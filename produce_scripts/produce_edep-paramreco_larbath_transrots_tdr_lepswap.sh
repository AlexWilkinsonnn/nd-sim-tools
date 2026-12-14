#!/bin/bash
################################################################################
# Script to produce edep-sim in LArBath geometry to process through
# rotation + translation throws to make ECC corrected ND-FD pairs.
# Using a configuration as close to the TDR production as I can.
# Also run through normal ND geometry to produce parameterised reco.
# NDCAFMaker dumper script heavily modified to work with LArBath
# events in the selection throws format.
# The GENIE rootracker is also passed through the mu -> e lepton swap
# (lepton_swap_rootracker.py) and run through edep-sim in LArBath a third time
# (electron LArBath depos, edep_larbath_swap.<seed>.root). These go through the
# untrimmed throws with exactly the ND throw and FD vertex of their muon partners
# (Edepsim_ana.py --fixed_throws_file) and are saved in the fd_deps_electron
# dataset of the output h5.
################################################################################
# Options

# Output parent folder: all outputs go in subfolders of it, created by the job if missing (out_mkdir).
# On the grid it comes from submit_stage1.sh (its default, or -o), at NERSC from submit_stage1_nersc.sh;
# this default is for runs without them.
OUT_PARENT_FOLDER=${OUT_PARENT_FOLDER:-/pnfs/dune/scratch/users/lorenzog/ndfd_pairs_test/FHC}

GENIE_OUTPATH="${OUT_PARENT_FOLDER}/genie"
EDEP_OUTPATH="${OUT_PARENT_FOLDER}/edep"
CAF_OUTPATH="${OUT_PARENT_FOLDER}/caf"
NDFD_ROOT_OUTPUT="${OUT_PARENT_FOLDER}/pair_root"
PAIR_H5_OUTPUT="${OUT_PARENT_FOLDER}/pair_allinfo_h5"
LOG_OUTPUT="${OUT_PARENT_FOLDER}/logs" # job stdout/stderr, FHC.<seed>.job.{out,err}

SAVE_GENIE=false
SAVE_GTRAC=false # GENIE rootracker (edep-sim input), original and lepton-swapped
SAVE_EDEP=false # edep-sim output (LArBath, original and lepton-swapped)
SAVE_EDEP_MAKECAF=false # summarised edep-sim for parameterised reco in mackeCAF
SAVE_CAF=false # currently parameterised reco caf
SAVE_NDFD_ROOT=false # nd and fd depo data after translation + rotation throws to select
SAVE_PAIR_H5=true # nd-fd paired data file
SAVE_LOGS=true # job stdout and stderr as text files in LOG_OUTPUT (also when the job fails)

# These dirs need to be in the job tarball
INPUTS_DIR="sim_inputs_larbath_selected_ndfd_pairs"
ND_CAFMAKER_DIR="ND_CAFMaker"
TRANSROTS_DIR="DUNE_ND_GeoEff"
VENV_DIR=".venv_3.9.2_ndfd_pairs"
LEPTON_SWAP_DIR="lepton_swap" # ndfd_depos/lepton_swap, added to the code tarball by submit_stage1.sh
UTILS_DIR="utils" # ndfd_depos/utils (count_events.py), added to the code tarball by submit_stage1.sh

GEOMETRY_LARBATH="LArBath_ndtopvol.gdml"
GEOMETRY_ND="MPD_SPY_LAr.gdml"
GEOMETRY_ND_DUMMY_EDEP="edep_dummy_MPD_SPY_LAr_geo.root"
TOPVOL_ND="volArgonCubeActive"
EDEP_MAC="dune-nd.mac"
EDEP_MAC_SWAP="dune-nd_swap.mac" # made at run time from EDEP_MAC, reading the swapped rootracker
EDEPSIM_ANA_CFG="UserConfig_tdr_nofdthrows.py"

MODE="neutrino"
HORN="FHC"
RHC=""
FLUX="dk2nu"
FLUXOPT="--dk2nu"
# FLUX="gsimple"
# FLUXOPT="--gsimple"
FLUXDIR="/cvmfs/dune.osgstorage.org/pnfs/fnal.gov/usr/dune/persistent/stash/Flux/g4lbne/v3r5p4/QGSP_BERT/OptimizedEngineeredNov2017"
OFFAXIS=0
OADIR="0m"

# mu -> e lepton swap (lepton_swap_rootracker.py options)
SWAP_CONSERVE="E"         # --conserve: lepton quantity kept, E (energy) or p (3-momentum)
SWAP_FRACTION_MISSING=1   # --fraction_missing: fraction of the lepton 4-momentum change lost to the remnant

INTERACTIVE=false # not running on grid

FIRST=$1
NPOT=$2 # 1e14 ~ 20-30 events

################################################################################

# Create an output folder (and its parents; no-op if it exists): ifdh for dCache (/pnfs, Fermilab grid),
# plain mkdir for a local file system (NERSC $SCRATCH: there ifdh mkdir_p works, but on an existing
# folder it first fails, waits ~25 s and retries, filling the log with errors). ifdh cp copies to both.
out_mkdir() {
  case $1 in
    /pnfs/*) ifdh mkdir_p "$1" ;;
    *) mkdir -p "$1" ;;
  esac
}

# Job logs: everything printed from here on also goes to job.out / job.err (jobsub still gets it too),
# copied at exit, whatever the exit status, to LOG_OUTPUT/FHC.<seed>.job.{out,err}.
# A job killed by the batch system (lifetime/memory exceeded) never reaches the exit trap: no logs then.
if [ "$INTERACTIVE" != true ] && [ "$SAVE_LOGS" = true ]; then
  JOB_DIR=$PWD
  exec 3>&1 4>&2
  exec > >(tee -a "$JOB_DIR/job.out") 2> >(tee -a "$JOB_DIR/job.err" >&2)
  save_logs() {
    local rc=$?
    echo "Exit status: $rc"
    exec 1>&3 2>&4  # close the pipes to tee, so the files are complete
    sleep 2
    cd "$JOB_DIR"
    # ifdh may not be set up yet (early failure) or lost after an environment reset
    if ! command -v ifdh >/dev/null; then
      source /cvmfs/dune.opensciencegrid.org/products/dune/setup_dune.sh >/dev/null 2>&1
      setup ifdhc v2_6_6
    fi
    local tag=${HORN}.${RNDSEED:-unknown_seed_$$}
    out_mkdir ${LOG_OUTPUT} >/dev/null 2>&1
    for s in out err; do
      if ifdh cp job.$s ${LOG_OUTPUT}/${tag}.job.$s >/dev/null 2>&1; then
        echo "log saved: ${LOG_OUTPUT}/${tag}.job.$s"
      else
        echo "WARNING: copy of job.$s to ${LOG_OUTPUT} failed"
      fi
    done
    exit $rc
  }
  trap save_logs EXIT
fi

# tarball files and folders
if [ "$INTERACTIVE" = true ]; then
  PROCESS=0 # or 1?
else
  echo "Running on $(hostname) at ${GLIDEIN_Site}. GLIDEIN_DUNESite = ${GLIDEIN_DUNESite}"
  cp -r ${INPUT_TAR_DIR_LOCAL}/${INPUTS_DIR} .
  cp -r ${INPUT_TAR_DIR_LOCAL}/${ND_CAFMAKER_DIR} .
  cp -r ${INPUT_TAR_DIR_LOCAL}/${TRANSROTS_DIR} .
  cp -r ${INPUT_TAR_DIR_LOCAL}/${LEPTON_SWAP_DIR} .
  cp -r ${INPUT_TAR_DIR_LOCAL}/${UTILS_DIR} .
  # the venv may come in a second tarball (submit_stage1.sh), unpacked in INPUT_TAR_DIR_LOCAL_1
  cp -r ${INPUT_TAR_DIR_LOCAL_1:-$INPUT_TAR_DIR_LOCAL}/${VENV_DIR} .
fi

RUNNO=$((${PROCESS}+${FIRST}))
RNDSEED=$(expr 1000000*${OFFAXIS}+${RUNNO}+1000000 | bc)
RNDSEED=`echo "$RNDSEED" | cut -f 1 -d '.'`

NEVENTS="-e ${NPOT}"

cp ${INPUTS_DIR}/* .
ls -a

# Don't try over and over again to copy a file when it isn't going to work
export IFDH_CP_UNLINK_ON_ERROR=1
export IFDH_CP_MAXRETRIES=1
export IFDH_DEBUG=0

# Dump the current clean environment to to env.sh so it can be restored when needed
echo "Saving environment env.sh"
declare -px > env.sh

# Setting up for genie stuff
source /cvmfs/dune.opensciencegrid.org/products/dune/setup_dune.sh
setup ifdhc v2_6_6

# Create the output folders now (ifdh cp does not, no-op if they exist): a bad path or missing
# permission stops the job here, not after hours of simulation
OUTDIRS="${PAIR_H5_OUTPUT}"
[ "$SAVE_LOGS" = true ] && OUTDIRS+=" ${LOG_OUTPUT}"
[ "$SAVE_GENIE" = true ] || [ "$SAVE_GTRAC" = true ] && OUTDIRS+=" ${GENIE_OUTPATH}"
[ "$SAVE_EDEP" = true ] || [ "$SAVE_EDEP_MAKECAF" = true ] && OUTDIRS+=" ${EDEP_OUTPATH}"
[ "$SAVE_CAF" = true ] && OUTDIRS+=" ${CAF_OUTPATH}"
[ "$SAVE_NDFD_ROOT" = true ] && OUTDIRS+=" ${NDFD_ROOT_OUTPUT}"
for d in $OUTDIRS; do
  out_mkdir $d || { echo "ERROR: cannot create output folder $d"; exit 1; }
done
echo "Output folders ready: $OUTDIRS"

setup dk2nugenie   v01_06_01f -q debug:e15
setup genie_xsec   v2_12_10   -q DefaultPlusValenciaMEC
setup genie_phyopt v2_12_10   -q dkcharmtau
setup geant4 v4_10_3_p01b -q e15:prof

# edep-sim needs to know where a certain GEANT .cmake file is...
G4_cmake_file=`find ${GEANT4_FQ_DIR}/lib64 -name 'Geant4Config.cmake'`
export Geant4_DIR=`dirname $G4_cmake_file`

# edep-sim needs to have the GEANT bin directory in the path
export PATH=$PATH:$GEANT4_FQ_DIR/bin

chmod +x copy_dune_flux
./copy_dune_flux --top ${FLUXDIR} --output flux_files --flavor ${MODE} --maxmb=300 ${FLUXOPT}

echo "flux_files:"
ls flux_files

# Modify GNuMIFlux.xml to the specified off-axis position
sed -i "s/<beampos> ( 0.0, 0.05387, 6.66 )/<beampos> ( ${OFFAXIS}, 0.05387, 6.66 )/g" GNuMIFlux.xml

export GXMLPATH=${PWD}:${GXMLPATH}
export GNUMIXML="GNuMIFlux.xml"

# I have no idea what changed to make the above cause gevgen to not find the GNuMIFlux.xml config.
# Note if you do export GXMLPATH=${PWD} instead it will find the correct xml but not run because
# it cannot find any splines
# NOTE Turns out I didnt need this, just having a fresh shell solved my problems (I didnt think
# this script could inherit anything important from my env but idk im dumb)
# export GXMLPATH=${PWD}:${GXMLPATH}
# export GNUMIXML="GNuMIFlux.xml"
# export GNUMIFLUXXML="${PWD}/GNuMIFlux.xml"
# export GDK2NUFLUXXML="${PWD}/GNuMIFlux.xml"

# Run GENIE
echo "Running gevgen"
gevgen_fnal \
    -f flux_files/${FLUX}*,DUNEND \
    -g ${GEOMETRY_ND} \
    -t ${TOPVOL_ND} \
    -L cm -D g_cm3 \
    ${NEVENTS} \
    --seed ${RNDSEED} \
    -r ${RNDSEED} \
    -o ${MODE} \
    --message-thresholds Messenger_production.xml \
    --cross-sections ${GENIEXSECPATH}/gxspl-FNALsmall.xml \
    --event-record-print-level 0 \
    --event-generator-list Default+CCMEC
    #-m ${GEOMETRY}.${TOPVOL}.maxpl.xml \
cp ${MODE}.${RNDSEED}.ghep.root input_file.ghep.root

# Convert the genie output to rootracker
echo "Running gntpc"
gntpc -i input_file.ghep.root -f rootracker \
      --event-record-print-level 0 \
      --message-thresholds Messenger_production.xml

# edep-sim wants number of events, but we are doing POT so the files will be slightly different
# get the number of events from the GENIE files to pass it to edep-sim
NPER=$(echo "std::cout << gtree->GetEntries() << std::endl;" | \
       genie -l -b input_file.ghep.root 2>/dev/null | \
       tail -1)

echo "NPER=${NPER}"

# mu -> e lepton swap of the rootracker: input_file.gtrac.root -> input_file_swap.gtrac.root
# It needs python3 + PyROOT + numpy, i.e. the root/venv env used below for the pair maker, so it runs
# in a subshell with that env; the GENIE env (and edep-sim v3_0_0) is kept for the three edep-sim runs.
echo "Running lepton swap (mu -> e) on the rootracker"
(
  unset $(comm -2 -3 <(\
          printenv | sed 's/=.*//' | sort) <(\
          sed -e 's/=.*//' -e 's/declare -x //' env.sh | sort))
  source env.sh
  source /cvmfs/dune.opensciencegrid.org/products/dune/setup_dune.sh
  setup root v6_22_08d -q e20:p392:prof
  source ${VENV_DIR}/bin/activate
  export PYTHONPATH=${PWD}/${VENV_DIR}/lib/python3.9/site-packages:${PYTHONPATH}
  python ${LEPTON_SWAP_DIR}/lepton_swap_rootracker.py input_file.gtrac.root input_file_swap.gtrac.root \
         --generator GENIE \
         --conserve ${SWAP_CONSERVE} \
         --fraction_missing ${SWAP_FRACTION_MISSING}
) || { echo "ERROR: lepton swap failed"; exit 1; }

# edep-sim reads its input file from the macro (/generator/kinematics/rooTracker/input in $EDEP_MAC):
# make a copy of the macro that reads the swapped rootracker
sed 's|^/generator/kinematics/rooTracker/input .*|/generator/kinematics/rooTracker/input input_file_swap.gtrac.root|' \
    ${EDEP_MAC} > ${EDEP_MAC_SWAP}
grep -q "rooTracker/input input_file_swap.gtrac.root" ${EDEP_MAC_SWAP} || \
  { echo "ERROR: no rooTracker/input line in ${EDEP_MAC}"; exit 1; }

setup edepsim v3_0_0 -q e19:prof

# We run edepsim once for each detector, plus once in LArBath on the lepton-swapped events

echo "Running edepsim"
edep-sim -C \
         -g ${GEOMETRY_LARBATH} \
         -o edep_larbath.${RNDSEED}.root \
         -e ${NPER} \
         $EDEP_MAC

edep-sim -C \
         -g ${GEOMETRY_ND} \
         -o edep_ND.${RNDSEED}.root \
         -e ${NPER} \
         $EDEP_MAC

echo "Running edepsim on the lepton-swapped (mu -> e) events in LArBath"
edep-sim -C \
         -g ${GEOMETRY_LARBATH} \
         -o edep_larbath_swap.${RNDSEED}.root \
         -e ${NPER} \
         $EDEP_MAC_SWAP

# Want to rollback environment to use old ND_CAFMaker scripts
# Unset all new env vars and then source the old env - probably overkill but it works
echo "Resetting env with env.sh"
unset $(comm -2 -3 <(\
        printenv | sed 's/=.*//' | sort) <(\
        sed -e 's/=.*//' -e 's/declare -x //' env.sh | sort))
source env.sh

source ${ND_CAFMAKER_DIR}/ndcaf_setup.sh
export GXMLPATH=${PWD}:${GXMLPATH}
export GNUMIXML="GNuMIFlux.xml"

echo "Running makeCAF dumpTree"
python dumpTree_tdr_nogeoeff_larbath.py --infile_edepsim edep_ND.${RNDSEED}.root \
                                        --edepsim_geometry edep_ND.${RNDSEED}.root \
                                        --outfile edep_dump_nd.${RNDSEED}.root

echo "Running makeCAF"
cd $ND_CAFMAKER_DIR
./makeCAF --infile ../edep_dump_nd.${RNDSEED}.root \
          --gfile ../${MODE}.${RNDSEED}.ghep.root \
          --outfile ../${HORN}.${RNDSEED}.nd.CAF.root \
          --fhicl ../fhicl.fcl \
          --seed ${RNDSEED} \
          ${RHC} \
          --oa ${OFFAXIS}
cd ..
pwd

# Reset env again for GeoEff rotations+translation
echo "Resetting env with env.sh"
unset $(comm -2 -3 <(\
        printenv | sed 's/=.*//' | sort) <(\
        sed -e 's/=.*//' -e 's/declare -x //' env.sh | sort))
source env.sh
pwd

source /cvmfs/dune.opensciencegrid.org/products/dune/setup_dune.sh
setup dunetpc v09_41_00_02 -q e20:prof
setup ifdhc v2_6_6
setup root v6_22_08d -q e20:p392:prof
setup duneutil v09_65_01d00 -q e20:prof
setup cmake v3_24_1
setup gcc v6_4_0
setup eigen v3_3_5
setup geant4 v4_10_6_p01e -q e20:prof
setup edepsim v3_2_0 -q e20:prof

unsetup -j libtorch # larsoft libtorch 1.6 on LD_LIBRARY_PATH breaks pip torch 2.x
source .venv_3.9.2_ndfd_pairs/bin/activate
if [ "$INTERACTIVE" = true ]; then
  export PYTHONPATH=${PWD}/${TRANSROTS_DIR}/lib:${PYTHONPATH}
  export LD_LIBRARY_PATH=${PWD}/${TRANSROTS_DIR}/lib:${LD_LIBRARY_PATH}
else
  export PYTHONPATH=${_CONDOR_JOB_IWD}/${TRANSROTS_DIR}/lib:${_CONDOR_JOB_IWD}/${VENV_DIR}/lib/python3.9/site-packages:${PYTHONPATH}
  export LD_LIBRARY_PATH=${_CONDOR_JOB_IWD}/${TRANSROTS_DIR}/lib:${LD_LIBRARY_PATH}
fi

echo "Listing available python packages..."
pip list

echo "PYTHONPATH=${PYTHONPATH}"
echo "LD_LIBRARY_PATH=${LD_LIBRARY_PATH}"

echo "Running translation + rotation throws to get selected nd-fd pairs"
mkdir n2fd_outputs
mkdir n2fd_outputs_trim
mkdir n2fd_outputs_electron
cd ${TRANSROTS_DIR}/app
python Edepsim_ana.py --config ../../${EDEPSIM_ANA_CFG} \
                      --out_dir ../../n2fd_outputs \
					  --caf_file ../../${HORN}.${RNDSEED}.nd.CAF.root \
                      ../../edep_larbath.${RNDSEED}.root # 1> /dev/null 2/ /dev/null
python Edepsim_ana.py --config ../../${EDEPSIM_ANA_CFG} \
                      --out_dir ../../n2fd_outputs_trim \
					  --caf_file ../../${HORN}.${RNDSEED}.nd.CAF.root \
            --vtx_file ../../n2fd_outputs/root_out/n2fd_paired_out.root \
            --trim ../../edep_larbath.${RNDSEED}.root # 1> /dev/null 2/ /dev/null
# Lepton-swapped (electron) events, untrimmed: no throws or selection of their own, each event gets the
# ND throw (vertex, phi) and FD vertex of the same entry of the muon pass above, so the same FD vertex
# position and orientation. Same CAF event list -> same entries; the GENIE vertex is checked per event.
if ! python Edepsim_ana.py --config ../../${EDEPSIM_ANA_CFG} \
                      --out_dir ../../n2fd_outputs_electron \
                      --caf_file ../../${HORN}.${RNDSEED}.nd.CAF.root \
                      --fixed_throws_file ../../n2fd_outputs/root_out/n2fd_paired_out.root \
                      ../../edep_larbath_swap.${RNDSEED}.root; then
  echo "ERROR: Edepsim_ana.py on the lepton-swapped events failed"
  exit 1
fi
echo "LS-ing n2fd_outputs following Edepsim_ana.py..."
cd ../../n2fd_outputs
ls -lrth ./*
cd ../n2fd_outputs_trim
ls -lrth ./*
cd ../n2fd_outputs_electron
ls -lrth ./*
cd ../

echo "Running nd-fd pair maker"
ls -lrth
# --electron_file: the swapped (electron) events skip step C (they are not ND events: no
# dumpTree/makeCAF) and the trim pass of step D. The pair maker writes their FD deposits to the
# fd_deps_electron dataset, for every written event (same eventIDs as fd_deps; mu -> e swapped if the
# primary lepton is a muon, unchanged otherwise, e.g. NC). Same entry as the muon pass; the job fails if
# the GENIE vertex, ND throw or FD vertex differ from the muon partner's.
python dumpTree_larndsimv0_3_4_transrots-paramreco.py --param_reco_file ${HORN}.${RNDSEED}.nd.CAF.root \
                                                      --electron_file n2fd_outputs_electron/root_out/n2fd_paired_out.root \
                                                      n2fd_outputs/root_out/n2fd_paired_out.root \
                                                      n2fd_outputs_trim/root_out/n2fd_paired_out.root \
                                                      ${HORN}.${RNDSEED}.ndfd_preco_pairs.h5

# Event counts through the chain, for the job log (read only: a failure here only prints a warning)
echo "Event count summary"
python ${UTILS_DIR}/count_events.py ${MODE}.${RNDSEED}.ghep.root input_file.gtrac.root input_file_swap.gtrac.root \
       edep_larbath.${RNDSEED}.root edep_ND.${RNDSEED}.root edep_larbath_swap.${RNDSEED}.root \
       ${HORN}.${RNDSEED}.nd.CAF.root n2fd_outputs/root_out/n2fd_paired_out.root \
       n2fd_outputs_trim/root_out/n2fd_paired_out.root n2fd_outputs_electron/root_out/n2fd_paired_out.root \
       ${HORN}.${RNDSEED}.ndfd_preco_pairs.h5 || echo "WARNING: event count summary failed"

echo "Copying files to dCache..."
if [ "$SAVE_GENIE" = true ]; then
  ifdh cp ${MODE}.${RNDSEED}.ghep.root ${GENIE_OUTPATH}/${HORN}.${RNDSEED}.ghep.root
fi
if [ "$SAVE_GTRAC" = true ]; then
  ifdh cp input_file.gtrac.root ${GENIE_OUTPATH}/${HORN}.${RNDSEED}.gtrac.root
  ifdh cp input_file_swap.gtrac.root ${GENIE_OUTPATH}/${HORN}.${RNDSEED}.swap.gtrac.root
fi
if [ "$SAVE_EDEP" = true ]; then
  ifdh cp edep_larbath.${RNDSEED}.root ${EDEP_OUTPATH}/${HORN}.${RNDSEED}.edep_larbath.root
  ifdh cp edep_larbath_swap.${RNDSEED}.root ${EDEP_OUTPATH}/${HORN}.${RNDSEED}.edep_larbath_swap.root
fi
if [ "$SAVE_EDEP_MAKECAF" = true ]; then
  ifdh cp edep_dump_larbath_nd.${RNDSEED}.root ${EDEP_OUTPATH}/${HORN}.${RNDSEED}.edep_dump_larbath_nd.root
fi
if [ "$SAVE_CAF" = true ]; then
  ifdh cp ${HORN}.${RNDSEED}.nd.CAF.root ${CAF_OUTPATH}/${HORN}.${RNDSEED}.nd.CAF.root
fi
if [ "$SAVE_NDFD_ROOT" = true ]; then
  ifdh cp n2fd_outputs/root_out/n2fd_paired_out.root ${NDFD_ROOT_OUTPUT}/${HORN}.${RNDSEED}.n2fd_paired_out.root
  ifdh cp n2fd_outputs_electron/root_out/n2fd_paired_out.root ${NDFD_ROOT_OUTPUT}/${HORN}.${RNDSEED}.n2fd_paired_out_electron.root
fi
if [ "$SAVE_PAIR_H5" = true ]; then
  if ifdh cp ${HORN}.${RNDSEED}.ndfd_preco_pairs.h5 ${PAIR_H5_OUTPUT}/${HORN}.${RNDSEED}.ndfd_preco_pairs.h5; then
    echo "h5 file saved: ${PAIR_H5_OUTPUT}/${HORN}.${RNDSEED}.ndfd_preco_pairs.h5"
  else
    echo "ERROR: copy of the h5 file to ${PAIR_H5_OUTPUT} failed"
    exit 1  # fail the job, so jobsub reports it (and mails with -m error)
  fi
else
  echo "h5 file not saved (SAVE_PAIR_H5=${SAVE_PAIR_H5})"
fi

