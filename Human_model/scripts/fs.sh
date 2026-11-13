#!/bin/bash

SCRIPT_DIR=$(cd $(dirname ${BASH_SOURCE[0]}); pwd)
TYPE=$1
ID=${2:-$SLURM_ARRAY_TASK_ID}
DIR=`pwd`
NODE_CPU=${SLURM_CPUS_ON_NODE:-8}
export LC_ALL=C

DATA_SPACE=$(df /data  | tail -n 1 | tr -s ' ' "\t" | cut -f 4)

if [ "$DATA_SPACE" -lt 5073741824 ]; then
  TMP_DIR="$DIR/tmp/$$"
else
  TMP_DIR="/data/$$"
fi

echo "Using $TMP_DIR for $ID"
mkdir "$TMP_DIR" -p

cd "$TMP_DIR" || exit

cp -sn $DIR/train.tab.*[0-9] .
cp $DIR/all.$TYPE.sample.info.$ID ./all.sample.info

ls *.tab.* | xargs -n 1 -P $NODE_CPU $SCRIPT_DIR/dim_reduction_single_step > /dev/null
cat *.bed > $DIR/all.$TYPE.tab.$ID

cd $DIR || exit
$SCRIPT_DIR/bed_select all.$TYPE.tab.$ID all.$TYPE.tab.$ID.out 1000

rm -rf "$TMP_DIR"
echo "$ID finished"
