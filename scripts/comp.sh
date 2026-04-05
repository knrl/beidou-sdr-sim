#!/bin/bash
cd "$(dirname "$0")/.."
gcc src/main.c src/util.c -I. -g -lm -O3 -o out
