#!/bin/bash

JOB_ID=$1
JOB_NAME=$2
ERROR_TABLE_FILE=$3

# exit when any command fails
set -e

pipe_track(){
exit_status=$1
error_command=$last_command
error_message=$exit_status
command_b_error=$(echo !-11)
if [ "$exit_status" -ne 1 ]
then
#sed -i "/${JOB_ID}\t${JOB_NAME}/s+$+\tERROR\t${error_command}\t${error_message}\t${command_b_error}+" $ERROR_TABLE_FILE
awk -v job_name="$JOB_NAME" -v job_id="$JOB_ID" \
-v error_command="$error_command" -v error_message="$error_message" -v command_b_error="$(echo $command_b_error)" \
'BEGIN{FS=OFS="\t"} {$2 ~ job_name && $1 ~ job_id {print $0 , "ERROR" , error_command, error_message, command_b_error}}' \
$ERROR_TABLE_FILE
else
awk -v job_name="$JOB_NAME" -v job_id="$JOB_ID" \
'BEGIN{FS=OFS="\t"} {$2 ~ job_name && $1 ~ job_id {print $0 , "OK"} \
$ERROR_TABLE_FILE
fi
}

# keep track of the last executed command
trap 'last_command=$current_command; current_command=$BASH_COMMAND' DEBUG

# echo an error message before exiting
trap 'status=$? ; pipe_track $status ; echo "\"${last_command}\" command filed with exit code $?."' EXIT
