# Third-party licenses — addendum for the Vina docking / Composants tiers — complément pour le docking Vina

**English**

Added to the list of `THIRD_PARTY_LICENSES.md`:

| Component | Role | License | Source |
|---|---|---|---|
| AutoDock Vina 1.2.5 | docking engine, shipped as `libvina.so` (separate process, unmodified sources) | Apache-2.0 | https://github.com/ccsb-scripps/AutoDock-Vina (tag `v1.2.5`) |
| Boost (filesystem, program_options, serialization, thread, system) | linked statically into Vina | Boost Software License 1.0 | https://www.boost.org |
| GNU C Library (glibc) and GCC runtime | linked statically into Vina | LGPL-2.1+ / GPL-3.0 with GCC Runtime Library Exception | as in section 2 |
| Meeko | reference for ligand/receptor preparation rules (algorithms re-implemented in Kotlin, no Meeko code is included) | LGPL-2.1 | https://github.com/forlilab/Meeko |
| RCSB Protein Data Bank | PDB files downloaded on request after typing a code | data: CC0 1.0 | https://www.rcsb.org |

Vina is built from the unmodified sources with the same SIGSYS entry stub as xtb (`tools/vina/stub/sysstub.S`, GPL-3.0, © 2026 Lilian Rouillé) and the options in `tools/vina/build_vina.sh`. The Apache-2.0 and BSL-1.0 licenses are compatible with GPL-3.0.

**Français**

Ajouts à la liste de `THIRD_PARTY_LICENSES.md` : AutoDock Vina 1.2.5 (moteur de docking, fichier `libvina.so`, processus séparé, sources non modifiées, Apache-2.0), Boost (liaison statique, licence Boost 1.0), glibc et bibliothèque d'exécution GCC (comme en section 2), Meeko (référence pour les règles de préparation ; algorithmes réécrits en Kotlin, aucun code de Meeko inclus ; LGPL-2.1), RCSB PDB (fichiers téléchargés à la demande après saisie d'un code ; données CC0 1.0). Vina est compilé depuis les sources non modifiées, avec le même point d'entrée SIGSYS que xtb (`tools/vina/stub/sysstub.S`, GPL-3.0) et les options de `tools/vina/build_vina.sh`.
