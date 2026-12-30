#!/usr/bin/env bash
# Compile AutoDock Vina 1.2.5 en exécutable STATIQUE (glibc), avec — sur aarch64 — le point d'entrée de
# contournement du filtre seccomp d'Android (stub/sysstub.S).
# Usage : build_vina.sh <dossier-source-vina> <sortie> [CXX] [CC] [libdir-boost] [include-boost]
set -euo pipefail
SRC="$(cd "$1" && pwd)"; OUT="$(realpath -m "$2")"; CXX="${3:-g++}"; CC="${4:-gcc}"
BLIB="${5:-/usr/lib/$(uname -m)-linux-gnu}"; BINC="${6:-/usr/include}"
HERE="$(cd "$(dirname "$0")" && pwd)"
# Exécution séquentielle (serial.patch) : obligatoire pour Android, voir le commentaire du patch.
# Serial execution (serial.patch): required on Android, see the comment inside the patch.
patch -p1 -N -r - -d "$SRC" < "$HERE/serial.patch" || true
W="$(mktemp -d)"
cat > "$W/Makefile" <<EOF
CXX=$CXX
FLAGS=-O3 -DNDEBUG -DVINA_SERIAL -std=c++14 '-DVERSION="v1.2.5"' -I$BINC -I$SRC/src/lib -DBOOST_TIMER_ENABLE_DEPRECATED -w
SRCS=\$(wildcard $SRC/src/lib/*.cpp) $SRC/src/main/main.cpp
OBJS=\$(patsubst %.cpp,$W/%.o,\$(notdir \$(SRCS)))
all: \$(OBJS)
vpath %.cpp $SRC/src/lib $SRC/src/main
$W/%.o: %.cpp
	\$(CXX) \$(FLAGS) -c \$< -o \$@
EOF
make -s -C "$W" -j"$(nproc)" all
EXTRA=""
if [ "$(uname -m)" = "aarch64" ] || [[ "$CC" == *aarch64* ]]; then
  mkdir -p "$W/s"; $CC -c "$HERE/stub/sysstub.S" -o "$W/s/sysstub.o"
  EXTRA="$W/s/sysstub.o -Wl,-e,sysstub_entry"
fi
$CXX -static -pthread -o "$OUT" "$W"/*.o $EXTRA \
  "$BLIB/libboost_filesystem.a" "$BLIB/libboost_program_options.a" "$BLIB/libboost_serialization.a" \
  "$BLIB/libboost_thread.a" "$BLIB/libboost_system.a"
rm -rf "$W"
echo "OK -> $OUT"
