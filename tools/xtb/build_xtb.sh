#!/usr/bin/env bash
# Compile xtb 6.7.1 en exécutable STATIQUE (glibc) pour Android arm64, avec le point d'entrée de
# contournement du filtre seccomp (sysstub.S, le même que pour Vina).
#
# Usage : build_xtb.sh <dossier-source-xtb> <sortie> [préfixe-compilateur]
#   build_xtb.sh xtb-src libxtb.so                        # compilation native (runner arm64)
#   build_xtb.sh xtb-src libxtb.so aarch64-linux-gnu-     # compilation croisée depuis x86_64
#
# Pré-requis : meson, ninja, gfortran, liblapack.a et libblas.a pour la cible (paquets liblapack-dev
# et libblas-dev en natif). IMPORTANT : -fno-tree-vectorize est obligatoire. À -O2 avec
# vectorisation automatique (gfortran 13, aarch64), le GRADIENT analytique d'xtb est faux —
# l'énergie reste correcte, mais toute optimisation de géométrie part à la dérive. Sans
# vectorisation, énergies, gradients, fréquences et charges sont identiques à ceux de la version
# officielle x86_64 (vérifié sur le benzène et un agrégat de 76 atomes).
set -euo pipefail
SRC="$(cd "$1" && pwd)"; OUT="$(realpath -m "$2")"; PFX="${3:-}"
HERE="$(cd "$(dirname "$0")" && pwd)"
B="$(mktemp -d)"
"${PFX}gcc" -c "$HERE/sysstub.S" -o "$B/sysstub.o"
LINK="['-static', '$B/sysstub.o', '-Wl,-e,sysstub_entry']"
OPTS=(-Dlapack=netlib -Dtblite=disabled -Dcpcmx=disabled -Dopenmp=true
      --default-library=static --buildtype=release -Doptimization=2
      -Dfortran_args=-fno-tree-vectorize)
if [ -n "$PFX" ]; then
  cat > "$B/cross.txt" <<EOF
[binaries]
c = '${PFX}gcc'
cpp = '${PFX}g++'
fortran = '${PFX}gfortran'
ar = '${PFX}ar'
strip = '${PFX}strip'
exe_wrapper = 'qemu-aarch64-static'
[built-in options]
c_link_args = $LINK
fortran_link_args = $LINK
[host_machine]
system = 'linux'
cpu_family = 'aarch64'
cpu = 'aarch64'
endian = 'little'
EOF
  (cd "$SRC" && meson setup "$B/b" --cross-file "$B/cross.txt" "${OPTS[@]}")
else
  (cd "$SRC" && meson setup "$B/b" "${OPTS[@]}" \
      -Dc_link_args="-static $B/sysstub.o -Wl,-e,sysstub_entry" \
      -Dfortran_link_args="-static $B/sysstub.o -Wl,-e,sysstub_entry")
fi
ninja -C "$B/b" -j"$(nproc)" xtb
"${PFX}strip" -o "$OUT" "$B/b/xtb"
rm -rf "$B"
echo "OK -> $OUT"
