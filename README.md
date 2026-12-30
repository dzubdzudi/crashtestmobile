# Lilian (mobile)

**English**

Lilian is an Android app (arm64, Android 8+) for building, optimizing and analyzing molecules **offline**, as a lightened version of the Lilian PC software. It shares its reproducibility codes (`LIL1,…`) with the PC version, so a calculation can be moved from one to the other with the **Copy** button and the **Paste a code** field.

Features:

- 2D / 3D editor: a 2D / 3D switch (one view at a time). The 2D drawing is connected to the 3D model: editing in 2D (atoms, bonds, ring templates, erase) updates the 3D geometry, and the 2D layout of existing atoms is never rearranged by 3D changes. Automatic hydrogens, undo/redo, distance measurement.
- xtb 6.7.1 with check boxes (GFN2-xTB, GFN1-xTB, GFN-FF; ALPB solvent; total charge; multiplicity): single point, optimization, frequencies/thermochemistry, Mulliken and CM5 charges, frontier orbitals, Fukui functions, **electrostatic potential (ESP)** mapped on the 0.002 e/bohr³ isodensity surface (computed from the xtb molden wavefunction). Relaxed 1D scan with timeline. Free mode.
- **AutoDock Vina 1.2.5 docking only**, embedded in the app (`libvina.so`). The ligand is the drawn molecule; the receptor comes from a PDB file or from a PDB code (the **only** step that uses the Internet: files.rcsb.org). Ligand and receptor preparation (AutoDock atom types, polar hydrogens, torsions, His tautomers, disulfides, metals) is built into the app, following Meeko. Poses are shown with the surrounding pocket; export of the complex (PDB) and of the poses (PDBQT).
- Reproducibility codes: `LIL1,XTB,…` and `LIL1,VINA,…`, same encoding as the PC version (geometry fingerprint `XYZ:` included). One code is produced per requested quantity because the PC format holds one task per code.

Removed compared with the PC version: NEB, 2D and 1D1D scans, MD, QtaiM/MM docking, smina, screening, pySCF, OpenMM, learning sheet, session and results management.

Limits: GFN2-xTB is semi-empirical (absolute energies are uncertain by several tens of kJ/mol). Vina scores are rough estimates of binding. Receptor preparation keeps standard residues and common metals only; cofactors and non-standard residues are dropped. Non-polar hydrogens of the ligand are not reconstructed in poses.

Build: put the contents of this folder at the **root** of the repository, then Actions → **Build APK** → Run workflow, and take the APK from the run's artifacts. Both native binaries are already committed in `app/src/main/jniLibs/arm64-v8a/`, so the workflow only runs Gradle: `libxtb.so` (xtb 6.7.1, 7.4 MB) and `libvina.so` (AutoDock Vina 1.2.5, 3.0 MB). Check that `.gitignore` does not exclude `*.so`. The two optional workflows `xtb.yml` and `vina.yml` rebuild those binaries from the public sources with the scripts in `tools/`.

Note on Vina: Android kills a process with SIGSYS when a statically linked C library creates a thread, because signals are masked while the thread is set up. Vina is therefore built to run serially (`tools/vina/serial.patch`, one line of `parallel.h`); docking uses a single core and takes a few minutes on a phone, so lower the exhaustiveness when it is too slow. xtb is unaffected, since it only creates threads when more than one core is requested.

Note for anyone rebuilding xtb for arm64: `-fno-tree-vectorize` is required. At `-O2` with automatic vectorization (gfortran 13, aarch64) the analytical gradient of xtb comes out wrong — energies stay correct, but any geometry optimization drifts away. Without vectorization, energies, gradients, frequencies and charges match the official x86_64 build to the last printed digit (checked on water, benzene and a 76-atom cluster).

License: GPL-3.0, © 2026 Lilian Rouillé. Third-party components: see `THIRD_PARTY_LICENSES.md`.

References: GFN2-xTB – C. Bannwarth, S. Ehlert, S. Grimme, *J. Chem. Theory Comput.* 2019, 15, 1652. xtb – C. Bannwarth et al., *WIREs Comput. Mol. Sci.* 2021, 11, e1493. AutoDock Vina – O. Trott, A. J. Olson, *J. Comput. Chem.* 2010, 31, 455; J. Eberhardt et al., *J. Chem. Inf. Model.* 2021, 61, 3891.

**Français**

Lilian est une application Android (arm64, Android 8+) pour construire, optimiser et analyser des molécules **hors connexion**, version allégée du logiciel Lilian PC. Elle partage ses codes de reproductibilité (`LIL1,…`) avec la version PC : un calcul passe de l'une à l'autre avec le bouton **Copier** et le champ **Coller un code**.

Fonctions :

- Éditeur 2D / 3D : bascule 2D / 3D (une seule vue à la fois). Le dessin 2D est relié au modèle 3D : modifier en 2D (atomes, liaisons, cycles modèles, gomme) met à jour la géométrie 3D, et la disposition 2D des atomes existants n'est jamais réarrangée par les changements 3D. Hydrogènes automatiques, annuler/rétablir, mesure de distance.
- xtb 6.7.1 avec cases à cocher (GFN2-xTB, GFN1-xTB, GFN-FF ; solvant ALPB ; charge totale ; multiplicité) : point simple, optimisation, fréquences/thermochimie, charges Mulliken et CM5, orbitales frontières, fonctions de Fukui, **potentiel électrostatique (ESP)** projeté sur la surface d'isodensité 0,002 e/bohr³ (calculé à partir de la fonction d'onde molden d'xtb). Scan relaxé 1D avec timeline. Mode libre.
- **Docking AutoDock Vina 1.2.5 uniquement**, embarqué dans l'application (`libvina.so`). Le ligand est la molécule dessinée ; le récepteur vient d'un fichier PDB ou d'un code PDB (c'est la **seule** étape qui utilise Internet : files.rcsb.org). La préparation du ligand et du récepteur (types d'atomes AutoDock, H polaires, torsions, tautomères de His, ponts disulfure, métaux) est intégrée, d'après Meeko. Les poses sont affichées avec la poche voisine ; export du complexe (PDB) et des poses (PDBQT).
- Codes de reproductibilité : `LIL1,XTB,…` et `LIL1,VINA,…`, même codage que la version PC (empreinte de la géométrie `XYZ:` incluse). Un code est produit par grandeur demandée, le format PC ne contenant qu'une tâche par code.

Retiré par rapport à la version PC : NEB, scans 2D et 1D1D, MD, docking QtaiM/MM, smina, criblage, pySCF, OpenMM, fiche d'apprentissage, gestion des sessions et des résultats.

Limites : GFN2-xTB est semi-empirique (énergies absolues incertaines de plusieurs dizaines de kJ/mol). Les scores Vina sont des estimations grossières. La préparation du récepteur garde les résidus standard et les métaux courants ; cofacteurs et résidus non standard sont écartés. Les H non polaires du ligand ne sont pas reconstruits dans les poses.

Compilation : placer le contenu de ce dossier à la **racine** du dépôt, puis Actions → **Build APK** → Run workflow, et récupérer l'APK dans les artefacts de l'exécution. Les deux binaires natifs sont déjà dans le dépôt, sous `app/src/main/jniLibs/arm64-v8a/`, et le workflow ne fait donc que lancer Gradle : `libxtb.so` (xtb 6.7.1, 7,4 Mo) et `libvina.so` (AutoDock Vina 1.2.5, 3,0 Mo). Vérifier que `.gitignore` n'exclut pas `*.so`. Les deux workflows facultatifs `xtb.yml` et `vina.yml` reconstruisent ces binaires depuis les sources publiques, avec les scripts de `tools/`.

Remarque sur Vina : Android tue le processus (SIGSYS) quand une bibliothèque C statique crée un thread, les signaux étant masqués pendant sa création. Vina est donc compilé en exécution séquentielle (`tools/vina/serial.patch`, une ligne de `parallel.h`) : le docking n'utilise qu'un cœur et prend quelques minutes sur un téléphone, d'où l'intérêt de baisser l'exhaustiveness s'il est trop lent. xtb n'est pas concerné, il ne crée des threads que si on lui demande plus d'un cœur.

Remarque pour qui recompile xtb pour arm64 : `-fno-tree-vectorize` est obligatoire. À `-O2` avec vectorisation automatique (gfortran 13, aarch64), le gradient analytique d'xtb est faux — les énergies restent correctes, mais toute optimisation de géométrie part à la dérive. Sans vectorisation, énergies, gradients, fréquences et charges sont identiques, jusqu'au dernier chiffre affiché, à ceux de la version officielle x86_64 (vérifié sur l'eau, le benzène et un agrégat de 76 atomes).

Licence : GPL-3.0, © 2026 Lilian Rouillé. Composants tiers : voir `THIRD_PARTY_LICENSES.md`.
