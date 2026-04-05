#!/bin/bash
cd "$(dirname "$0")/.."
gcc src/main.c src/util.c decode_beidou/src/beidou_subframe.c decode_beidou/src/navigation_engine.c -I. -g -lm -O3 -o out
