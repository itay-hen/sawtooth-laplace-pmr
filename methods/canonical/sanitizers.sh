#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export ASAN_OPTIONS=detect_leaks=0
export UBSAN_OPTIONS=halt_on_error=1
for variant in heat local bridge; do
 case $variant in
 heat) opt='-DHEN_UPMR -DROOT_HEAT pmr.cpp';;
 local) opt='local.cpp';;
 bridge) opt='-DRAW local.cpp';;
 esac
 g++ -std=c++17 -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -no-pie $opt -o "sanitize_$variant"
 "./sanitize_$variant" 4 2 1 .6 .45 22222 4 512 2 >/dev/null
 "./sanitize_$variant" 16 16 4 .6 .45 22223 4 2048 2 >/dev/null
 "./sanitize_$variant" 64 64 2 .6 .45 22224 4 1024 2 >/dev/null
 echo "$variant passed"
done
