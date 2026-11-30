#!/bin/bash
do_stack=$1
debug=$2

MODULE_PATH=$HOME/DATA/envs/conda/multiqc_1.25.2

if [ -z "$(command -v conda)" ]
then
. $HOME/envs/modules/miniconda3.sh
eval "$(conda shell.bash hook)"
fi



if [ "$debug" == "debug" ]
then
CONDA_ACTIVATE_COMMAND="source"
else
CONDA_ACTIVATE_COMMAND="conda"
fi

if [ "$do_stack" == "stack" ]
then
echo "stack on"
$CONDA_ACTIVATE_COMMAND activate --stack $MODULE_PATH
else
$CONDA_ACTIVATE_COMMAND activate $MODULE_PATH
fi
