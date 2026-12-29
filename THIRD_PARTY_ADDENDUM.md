# Third-party licenses — addendum for the Vina docking / Composants tiers — complément pour le docking Vina

**English**

Added to the list of `THIRD_PARTY_LICENSES.md`:

| Component | Role | License | Source |
|---|---|---|---|
| AutoDock Vina 1.2.5 | docking engine, shipped as `libvina.so` (separate process, unmodified sources) | Apache-2.0 | https://github.com/ccsb-scripps/AutoDock-Vina (tag `v1.2.5`) |
| Boost (filesystem, program_options, serialization, thread, system) | linked statically into Vina | Boost Software License 1.0 | https://www.boost.org |
| GNU C Library (glibc) and GCC runtime | linked statically into Vina | LGPL-2.1+ / GPL-3.0 with GCC Runtime Library Exception | as in section 2 |
| xtb 6.7.1 | semi-empirical engine, shipped as `libxtb.so` (separate process, unmodified sources, rebuilt for arm64) | LGPL-3.0-or-later | https://github.com/grimme-lab/xtb (tag `v6.7.1`) |
| mctc-lib, toml-f, s-dftd3, dftd4, multicharge, mstore | xtb build dependencies, linked statically | Apache-2.0 / MIT | fetched by meson from their own repositories |
| Reference LAPACK / BLAS 3.12 | linear algebra, linked statically into xtb | BSD-3-Clause (modified) | https://github.com/Reference-LAPACK/lapack |
| Meeko | reference for ligand/receptor preparation rules (algorithms re-implemented in Kotlin, no Meeko code is included) | LGPL-2.1 | https://github.com/forlilab/Meeko |
| RCSB Protein Data Bank | PDB files downloaded on request after typing a code | data: CC0 1.0 | https://www.rcsb.org |

xtb is built from the unmodified sources of release 6.7.1 with `tools/xtb/build_xtb.sh`, which also lets anyone relink the executable with a modified xtb, as LGPL-3.0 requires. Vina is built from the unmodified sources with the same SIGSYS entry stub as xtb (`tools/vina/stub/sysstub.S`, GPL-3.0, © 2026 Lilian Rouillé) and the options in `tools/vina/build_vina.sh`. The Apache-2.0 and BSL-1.0 licenses are compatible with GPL-3.0.

**Français**

Ajouts à la liste de `THIRD_PARTY_LICENSES.md` : xtb 6.7.1 (moteur semi-empirique, fichier `libxtb.so`, processus séparé, sources non modifiées recompilées pour arm64, LGPL-3.0-or-later ; le script `tools/xtb/build_xtb.sh` permet aussi de réassembler l'exécutable avec un xtb modifié, comme l'exige la LGPL), ses dépendances de compilation (mctc-lib, toml-f, s-dftd3, dftd4, multicharge, mstore ; Apache-2.0 ou MIT), LAPACK/BLAS de référence 3.12 (BSD-3-Clause modifiée), AutoDock Vina 1.2.5 (moteur de docking, fichier `libvina.so`, processus séparé, sources non modifiées, Apache-2.0), Boost (liaison statique, licence Boost 1.0), glibc et bibliothèque d'exécution GCC (comme en section 2), Meeko (référence pour les règles de préparation ; algorithmes réécrits en Kotlin, aucun code de Meeko inclus ; LGPL-2.1), RCSB PDB (fichiers téléchargés à la demande après saisie d'un code ; données CC0 1.0). Vina est compilé depuis les sources non modifiées, avec le même point d'entrée SIGSYS que xtb (`tools/vina/stub/sysstub.S`, GPL-3.0) et les options de `tools/vina/build_vina.sh`.
