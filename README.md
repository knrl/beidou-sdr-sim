# BeiDou SDR Simulator

A research project for generating BeiDou B1 (1561.098 MHz) baseband I/Q samples and processing them with a software receiver. Built for academic study of GNSS signal processing, satellite navigation algorithms, and SDR-based receiver design. Not intended for production or operational use.

## Build

```bash
mkdir build && cd build
cmake ..
make
```

Or directly with GCC:

```bash
gcc src/main.c src/util.c -Iinclude -lm -O3 -o beidou-sdr-sim
```

## Quick Start

```bash
# Static position (lat, lon, height)
./build/run -e data/BRDC00IGS_R_20212250000_01D_MN.rnx -l 29.286502,41.032669,100

# ECEF coordinates
./build/run -e data/BRDC00IGS_R_20212250000_01D_MN.rnx -c 3967283.154,1022538.181,4872414.484

# Dynamic mode with NMEA input
./build/run -e data/BRDC00IGS_R_20212250000_01D_MN.rnx -g nmea.gga -d 300
```

This produces `beidousim.bin` (16-bit I/Q by default).

## Options

| Flag | Description | Default |
|------|-------------|---------|
| `-e <file>` | RINEX V3.x navigation file (required) | - |
| `-l <lat,lon,hgt>` | Static position (geodetic) | - |
| `-c <x,y,z>` | Static position (ECEF, meters) | - |
| `-u <file>` | User motion file (dynamic mode) | - |
| `-g <file>` | NMEA GGA stream (dynamic mode) | - |
| `-t <YYYY/MM/DD,hh:mm:ss>` | Scenario start time | - |
| `-T <YYYY/MM/DD,hh:mm:ss>` | Overwrite TOC/TOE to start time | - |
| `-d <seconds>` | Duration (max 300 dynamic, 86400 static) | - |
| `-o <file>` | Output file | `beidousim.bin` |
| `-s <Hz>` | Sampling frequency | `2600000` |
| `-b <1\|8\|16>` | I/Q bit depth | `16` |
| `-i` | Disable ionospheric delay | off |
| `-v` | Verbose channel info | off |

## Transmit with bladeRF

```
bladeRF-cli -s scripts/bladerf.script
```

Or manually in `bladeRF-cli -i`:

```
set frequency 1561.09M
set samplerate 2.6M
set bandwidth 2.5M
set txvga1 -25
cal lms
cal dc tx
tx config file=beidousim.bin format=bin
tx start
tx wait
```

## Run Tests

```bash
cd build && ctest
```

## License

[MIT](LICENSE)
