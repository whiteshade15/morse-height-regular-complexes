#!/bin/sh
# Expected last line: RUN COMPLETE. About 2 minutes. Needs python3 and g++.
set -e
cd "$(dirname "$0")"
python3 verify.py
PYTHONHASHSEED=0 python3 certificate53.py
g++ -O3 -std=c++17 -o /tmp/check_height check_height.cpp
/tmp/check_height 2 14 13058 14474 5669 2406 1355 944 4346 5006 6555 9174 7490 13526 14936 | tee /tmp/check_height.out
grep -q "two rounds suffice: NO" /tmp/check_height.out
echo "RUN COMPLETE"
