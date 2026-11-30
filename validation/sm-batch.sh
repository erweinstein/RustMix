#!/bin/sh
# Runs one of SuperMix's computing engines in batch mode under Wine (hlm-desktop image), no network.
#   sm-batch.sh ENGINE WORKDIR INPUT.inp OUTPUT.out
# ENGINE: mixrega (categorical outcomes) or mixregb (continuous outcomes); the .exe must sit in WORKDIR's
# parent's bin/ folder (/home/claude/supermix/bin), with the helper engines mixregb calls for some models
# (smixlinear2.exe for autocorrelated errors, from the installer's cabinet); WINEPATH lets it find them.
# Output files land in WORKDIR.
set -e
E=$1; W=$(cd "$2" && pwd); shift 2
chmod a+rwx "$W"; chmod a+rw "$W"/* 2>/dev/null || true
timeout "${TIMEOUT:-300}" docker run --rm --network none -u student -e WINEDEBUG=-all -e HOME=/home/student -e "WINEPATH=Z:\\smbin" \
  -v "$W:/work" -v /home/claude/supermix/bin:/smbin:ro -w /work --entrypoint wine hlm-desktop:latest "Z:\\smbin\\$E.exe" "$@"
