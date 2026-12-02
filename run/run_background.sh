#!/usr/bin/env bash
#
# Write pickles and cutflow for one file of a background sample.
#
# Run like:
# > ./run_background.sh
# > MAIA_DETECTOR=v06 MAIA_RESOLUTION=00um MAIA_FILE=3 ./run_background.sh
#
set -eo pipefail
cd "$(dirname "$0")"
source env.sh

GEO=${MAIA_DETECTOR:-v06}
SMEAR=${MAIA_RESOLUTION:-10um}
DATASET=${MAIA_DATASET:-neutrinoGun100}
FILE=${MAIA_FILE:-0}
INPUT=/ceph/users/atuna/work/maia/maia_datasets/samples/${GEO}/${DATASET}/${SMEAR}/${DATASET}_digi_${FILE}.slcio
PKL_DIR=../output/${GEO}_${DATASET}_digi_${SMEAR}
mkdir -p ${PKL_DIR}

set -x
ls ${INPUT}
maia_doublets \
  -i ${INPUT} \
  --geo ${GEO} \
  --dataset ${DATASET} \
  --digi \
  --smear ${SMEAR} \
  --cutflow ${PKL_DIR}/cutflow_${FILE}.ndjson \
  --write-mcps ${PKL_DIR}/mcps_${FILE}.pkl \
  --write-hits ${PKL_DIR}/hits_${FILE}.pkl \
  --write-mds ${PKL_DIR}/mds_${FILE}.pkl \
  --write-t2s ${PKL_DIR}/t2s_${FILE}.pkl \
  --write-t4s ${PKL_DIR}/t4s_${FILE}.pkl \
  --write-t8s ${PKL_DIR}/t8s_${FILE}.pkl \
  --fast-mds
