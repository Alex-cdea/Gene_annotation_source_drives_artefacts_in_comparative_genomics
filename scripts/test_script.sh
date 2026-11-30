#!/bin/bash

echo "This script ran at $(date)."
echo $(dirname $(realpath -s "$0"))
exit