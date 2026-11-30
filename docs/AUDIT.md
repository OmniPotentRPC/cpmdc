# Documentation audit

This audit checks the cpmdc documentation at commit `cf75065`.
cpmdc is the C layer that embeds the OpenCPMD release of the Car-Parrinello
Molecular Dynamics (CPMD) code.
The audit grades the nine items of the
[One Good Tutorial](https://onegoodtutorial.org) checklist (version 1).
It also sorts the pages under `tutorials/`, `howto/`,
`reference/`, and `explanation/`, plus the generated
`api/` pages, into the four [Diataxis](https://diataxis.fr) quadrants.
Its sources are `README.md`, `LICENSE`, `meson.build`, `pixi.toml`, the Org
files under `docs/orgmode/`, and the Sphinx configuration under `docs/source/`.
The `mkrst` task exports the Org files to reStructuredText pages under
`docs/source/` at build time.
Git tracks the Org files but not those exported pages, so the audit reads the
Org files.

## Checklist

Each row gives one checklist item a grade of pass, partial, missing, or not
applicable.
Eight rows name a file behind the grade.
The evidence for those eight rows follows under the table, one paragraph per row
in table order.
The Acknowledgments row is not applicable and names no file.

| Item | Status | Evidence |
| --- | --- | --- |
| Synopsis | pass | `README.md` and `docs/orgmode/index.org` each open with a synopsis. |
| Tutorial | partial | `docs/orgmode/tutorials/first-energy.org` is a lesson whose default half fails on a fresh run. |
| Contact information | missing | `README.md` and the pages under `docs/orgmode/` give no place for questions or bug reports. |
| Install instructions | pass | `docs/orgmode/howto/install.org` builds and installs the library from source. |
| Citation instructions | missing | The tree has no `CITATION.cff`, and no page explains how to cite. |
| Contribution statement | partial | `docs/orgmode/contributing/index.org` never says that contributions are welcome. |
| Reference material | pass | The pages under `docs/orgmode/reference/` and the generated `api/` pages form the reference. |
| Licensing statement | partial | `LICENSE` names the license, but `README.md` and the built site do not. |
| Acknowledgments | not applicable | |

For the synopsis, `README.md` opens with a paragraph of two sentences.
They call cpmdc the C application binary interface (ABI) layer for embedding
OpenCPMD in OmniPotentRPC tools, and they list CPMD setup, geometry steps,
feature discovery, and result messages.
The overview in `docs/orgmode/index.org` opens with a paragraph of three
sentences.
The third sentence says that hosts pass method setup once and pass geometry for
each calculation step.

`docs/orgmode/tutorials/first-energy.org` is a complete lesson, but its default
half fails on a fresh run.
Its link step calls `$CC` and `$FC`.
`libcpmdc.so` depends on `libmpi.so.40` inside the Pixi shell that the tutorial
opens.
The link then stops on undefined Message Passing Interface (MPI) symbols such as
`MPI_Allreduce`.
Its transcripts show `0.958703657646`, `888` bytes, and `cpmdc/0.2.0`.
A run at `cf75065` prints `0.958703877646`, `816` bytes, and `cpmdc/0.3.0`.
`docs/orgmode/tutorials/eon-rgpot.org` shows no expected output for the eOn
minimisation.

The tutorials name no place to ask a question or report a bug, and neither does
any other page under `docs/orgmode/` or `README.md`.
The only link to the repository is a GitHub icon in the site header, set by
`github_url` in `docs/source/conf.py`.

The install guide in `docs/orgmode/howto/install.org` builds the default library
with `pixi run test-stub` or with three Meson commands.
The guide then installs the library and checks it with `pkg-config`.
`README.md` repeats the default build.
No page names a binary package, so every install that the docs describe builds
from source.

No page in the docs names a way to cite cpmdc or OpenCPMD, and `README.md` names
none either.
The tree has no `CITATION.cff`.
Two pages carry a digital object identifier (DOI),
`howto/opencpmd-archive.org` and `explanation/simd-paths.org`, and both cite
third-party work.

The contributing page in `docs/orgmode/contributing/index.org` lists the checks
to run and the files to touch for a new keyword.
It never says that contributions are welcome or where to send them.
`README.md` has no link to it.
The start table of `docs/orgmode/index.org` links it under "Edit these docs".
The Contributing toctree on that page lists it.
`docs/orgmode/reference/feature-inventory.org` links it from the "Add a row"
section.

The pages under `docs/orgmode/reference/` cover the C ABI, environment
variables, `CPMDParams` fields, the CPMD option mapping, the feature inventory,
the surface map, and a glossary.
The command `pixi run -e docs doxybuild` generates more pages under `api/` from
the public headers.

No pages that the docs build generates name the license, and neither does
`README.md`.
`LICENSE` is the Massachusetts Institute of Technology (MIT) License, with
"cpmdc developers" as the copyright holder.
`docs/source/conf.py` sets the copyright line in the footer.

## Diataxis split

Each row names the pages in one quadrant and says how well they fit it.

| Quadrant | Pages | Fit |
| --- | --- | --- |
| Tutorial | `first-energy`, `eon-rgpot`, `quickstart` | `first-energy` fits the quadrant, `eon-rgpot` fits it in part, and `quickstart` does not. |
| How-to | `install`, `opencpmd-archive`, `write-cpmdparams`, `embedding`, `mpi`, `wavefunction-optimiser`, `debug-deck`, `troubleshooting` | Each page starts from a goal. |
| Reference | `c-abi`, `environment`, `cpmdparams-schema`, `cpmd-options`, `feature-inventory`, `surface-map`, `glossary`, generated `api/` | These pages fit the quadrant. |
| Explanation | `architecture`, `routes`, `wavefunction-state`, `mpi-model`, `simd-paths` | Each page explains one part of the design and fits the quadrant. |

In the Tutorial quadrant, `first-energy` is a lesson with a result at each step.
`eon-rgpot` reads like a lesson, but it needs an `eonclient` built with rgpot.
It also shows no result to compare against.
`quickstart` mixes how-to and reference material.
Its work loop, test selection, and failure tables serve readers who already know
the project.

In the How-to quadrant, the `embedding` page runs long, and it repeats call
contracts that `reference/c-abi` also covers.

`README.md` contains the public ABI surface, a four-row option-mapping sample,
the feature identifier (ID) namespaces, and the inventory tests.
`docs/orgmode/index.org` repeats the option-mapping sample with small wording
changes and has a four-row runtime-contract table.
The namespace table also appears in `docs/orgmode/reference/cpmd-options.org`,
with one more row for `params.inputSections.system.*`.
The inventory tests also appear in
`docs/orgmode/contributing/index.org`, and 11 of the 15 appear in `docs/orgmode/reference/feature-inventory.org`.
The ABI function list also appears, by section, in
`docs/orgmode/reference/c-abi.org`.
The "Version" section in `README.md` describes 0.1.0, while `meson.build`
declares 0.3.0.

## Ranked gaps

This section lists the gaps from most to least urgent.
The tutorial comes first, because One Good Tutorial treats it as the item new
users need most.
A reader who follows it at `cf75065` stops at the link step of the first
program.
Missing items come next, then the other partial items, then the remaining
problems.
Within each group, items that a reader needs while using the code come before
items needed only afterwards.

1. **The tutorial fails on a fresh run.**
   Link the host in `tutorials/first-energy.org` with the MPI compiler wrappers
   from the Pixi environment.
   Replace both transcripts with output from a fresh run of the default and
   OpenCPMD builds.
2. **Contact information is missing.**
   Name the GitHub issue tracker in the README and the docs index.
   Questions and bug reports go there.
3. **Citation instructions are missing.**
   Add a `CITATION.cff`, and add a short section on citing cpmdc and OpenCPMD to
   the README and the docs index.
   The project has to supply the citation record (authors, version, and any
   DOI), because the tree has none.
4. **The license goes unnamed.**
   Name the MIT License in the README and the docs index, and link `LICENSE`.
5. **The contribution statement is thin.**
   Start `contributing/index.org` with a sentence on which contributions are
   welcome and how to send them.
   Link that page from the README.
6. **Quickstart sits among the tutorials.**
   The page stays at `tutorials/quickstart.org`, so its published address, the
   toctree, and the links keep working.
   Its move into `howto/` is deferred.
7. **The eOn tutorial shows no output.**
   Add the `results.dat` and final energy from a real run to
   `tutorials/eon-rgpot.org`.
8. **Stale version text and duplicated tables.**
   Update the "Version" section in `README.md`.
   Replace the README tables that repeat the reference pages with links to those
   pages.

The Pixi `lychee` task passes `--config .lychee.toml`, but that file is not in
the tree, so the task stops before it checks any link.

## Re-check

This section grades the checklist again on top of commit `c631ed9`.
It counts the changes that add `CITATION.cff`, the generated version line in
`README.md`, and `.lychee.toml`.

| Item | At `cf75065` | Now | Closed by |
| --- | --- | --- | --- |
| Synopsis | pass | pass | |
| Tutorial | partial | pass | the MPI link step of [#9](https://github.com/OmniPotentRPC/cpmdc/pull/9) |
| Contact information | missing | pass | the issue tracker sections of [#10](https://github.com/OmniPotentRPC/cpmdc/pull/10) |
| Install instructions | pass | pass | |
| Citation instructions | missing | pass | `CITATION.cff` and the Citation sections |
| Contribution statement | partial | pass | the opening of the contributing guide in [#10](https://github.com/OmniPotentRPC/cpmdc/pull/10) |
| Reference material | pass | pass | |
| Licensing statement | partial | pass | the License sections of [#10](https://github.com/OmniPotentRPC/cpmdc/pull/10) |
| Acknowledgments | not applicable | not applicable | |

The default half of the first tutorial, `tutorials/first-energy.org`, ran again
under GCC 13.3, Open MPI 4.1.6, and Cap'n Proto 1.0.1.
It prints the transcripts on the page: `0.958703877646`, `816` bytes, and
`cpmdc/0.3.0 available=0`.
The OpenCPMD half was not run again.

`CITATION.cff` names the author, the version, the license, and the repository,
and it carries no DOI.
`scripts/release_assert.py` regenerates its version and the README version line
from `version.txt`.
The Citation sections ask a paper with OpenCPMD energies to cite OpenCPMD by its
repository, because OpenCPMD ships no citation file.

Ranked gaps one to five are closed, and so is the README Version section of gap
eight.
Quickstart still sits among the tutorials, and its move stays deferred.
`tutorials/eon-rgpot.org` still shows no `results.dat` or final energy, because
no run of eOn through rgpot is on record.
The README tables stay, because
`tools/check_feature_inventory.py` and `tests/test_inventory_docs.py` require
the README to list each ABI symbol, the feature ID namespaces, and the inventory
tests.
A change that replaces them with links has to move those checks to the reference
pages first.

`pixi run lychee` now reads `.lychee.toml` and checks 71 links.
The two links to `CITATION.cff` on the `main` branch fail until that file lands
there.

### Gaps seven and eight

This part grades gaps seven and eight again on top of commit `c6cccb2`.
Both are closed.

Gap seven is closed.
`tutorials/eon-rgpot.org` now shows the `results.dat`, the final energy of
-464.1301944953 eV, and the versions of a real run: rgpot `5fec533f` (3.7.0),
eOn `579738a93` (3.6.0), OpenCPMD `062582b` with the archive patches, GCC
14.3.0, Open MPI 5.0.10, and Cap'n Proto 1.4.0.
The run fixed four steps that did not work as written:

- The page did not say how to build `eonclient`.
  It now has a section that builds rgpot and eOn into one prefix.
- The `pixi.toml` of eOn does not parse under Pixi 0.84.2, so the page builds
  eOn in the cpmdc Pixi environment, with Eigen 3.4 from `pixi global`.
- eOn builds the MPI rgpot potential only when it is configured with
  `-Dwith_mpi=enabled`, because `RGPOT_HAS_MPI` is in `rgpot-mpi.pc` and not in
  `rgpot.pc`.
- On four ranks, every rank stopped with
  `ranks_per_image=0 does not divide the MPI world`.
  rgpot opens the cpmdc session before eOn binds the calculator communicator,
  and `cpmdc_adopt_calculator_comm` refused any live session.
  It now refuses only a session that has evaluated, and the `adopt-comm` tests
  cover both cases.
  The four-rank run ends 1.2e-9 eV from the one-rank energy.

The first call of that minimisation reaches -17.05583351 Hartree, and the
OpenCPMD half of `tutorials/first-energy.org` ran again with the same toolchain
and matched the energy and forces on its page.
`results.dat` reports `rgpot_version` 3.2.0, which is a constant compiled into
eOn and not the version of the linked rgpot.

Gap eight is closed.
The README links to `reference/c-abi.org`, `reference/cpmd-options.org`, and
`reference/feature-inventory.org` instead of copying their tables.
`feature-inventory` now requires each ABI symbol, as a whole word, in the C ABI
reference, and each namespace term in the option reference.
`inventory-docs` requires each inventory and docs test in the feature inventory
reference, which now lists all of them.
`cpmd-public-abi-inventory` removes `cpmdc_session_create` from a copy of the C
ABI reference and expects the check to fail.

Five newsfragments linked to pages by paths that only resolve from the
repository root, so lychee failed on them.
They now give the paths as code, and lychee finds no broken link inside the
tree.

### Gap seven, fresh run

Gap seven stays closed.
At commit `2a62d2a` `tutorials/eon-rgpot.org` already showed the `results.dat`
and final energy of a real run.
A fresh run of the page on a clean checkout, with its pinned rgpot and eOn
commits and the toolchain it names, reproduced those numbers: 7 force calls and
-464.1301944953 eV on OpenCPMD, and -4.641301944941e+02 in `results.dat` on four
ranks.
No build or run step needed a change.
The page now also shows the default-build transcript of the same minimisation
(39 iterations, 79 force calls, 10.63288405405 eV), eOn's `[Matter]` table with
the force norm of each iteration, the SCF iterations of each force call, and the
tolerances a reader should expect.
`tests/test_tutorials_run.py` checks the default-build numbers, and the OpenCPMD
numbers when the library links OpenCPMD, whenever an `eonclient` is available.

### Gaps six and eight

This part grades gaps six and eight again on top of commit `7c90229`.
Both are closed.

Gap six is closed by `docs(howto): move the build-and-test page under howto`.
The build-and-test page is now `howto/quickstart.org`, in the How-To toctree.
Its list of Meson test suites moved to the reference page
`reference/build-options.org`.
`tutorials/quickstart.org` is an orphan page that links to the new page and
refreshes to it, so the published address keeps working.
The docs build has no redirect extension, and the change adds none.
`readme-navigation` skips orphan pages.

Gap eight is closed by
`docs(readme): link the reference pages instead of copying their tables`.
At `7c90229` the README still carried the session sample and session contract of
`reference/c-abi.org`, the carrier table and mapping rules of `reference/cpmd-options.org`,
and the inventory test list of `reference/feature-inventory.org`.
Each of those sections is now two sentences and a link.
The option mapping gained the three manual lines of the old option-mapping
sample and a carrier row for catalog sections.
It no longer says that `feature-inventory` reads the README.
`docs/orgmode/index.org` had already dropped its option-mapping sample and its
runtime-contract table, and it links to the reference pages.

The embedding item is closed:
`howto/embedding.org` is now ordered by host task and links to `reference/c-abi.org`
for the call contracts it used to repeat.

## Diataxis follow-up

`tutorials/quickstart.org` is now the how-to "Build and test cpmdc" and sits in
the How-To toctree.
Its file stays under `tutorials/`, so its published address and the links to it
keep working.
Its OpenCPMD section points at the install how-to, its common failures moved to
the troubleshooting how-to, and its three test tables are one.
The Meson options and Pixi tasks of the install how-to moved to the reference
page `reference/build-options.org`.
The README Documentation section links every page under `docs/orgmode`, and
`readme-navigation` fails when one is missing.
`tutorials/eon-rgpot.org` shows the `results.dat` of a real run.

The GROMACS and LAMMPS how-tos keep their steps.
Their interface conventions are in
`reference/gromacs.org` and `reference/lammps.org`, their route choice and
measured runs in `explanation/md-engines.org`, and their test descriptions in
the contributing guide.
The patch internals of the OpenCPMD archive how-to, and the force-export account
of the embedding how-to, are in `explanation/opencpmd-patches.org`.
The embedding how-to links to the C ABI reference for the contracts it used to
repeat.
The recentring physics left the environment reference for
`explanation/isolated-cells.org`.
The landing page links to the reference tables instead of copying them.
`reference/surface-map.org` stays in the reference: it lists what the library
exports and parses.

## On develop

The audit commits now sit on develop at `c200389`, which adds the ASE calculator
`cpmdc.ase` and its how-to, `howto/ase.org`.
The rename to `CPMDCError` reaches the calculator: `CalculationFailed` is a
`CPMDCError`, and the how-to and the calculator tests use the new name.
`docs-examples` runs the blocks of the how-to.

The checks now cover the calculator.
`reference-contract` skipped `cpmdc.ase`, which had no `__all__`, and read no
class members.
It now requires an
`__all__` in every module of `python/cpmdc`, and each public member of an exported class in the Python reference, which gained `CPMDCCalculator.implemented_properties`,
`ignored_changes`, and `discard_results_on_any_change`.
`readme-navigation` searched the whole README, so it passed while the
Documentation section left out `howto/ase.org`.
It now reads that section alone, and the section lists the page.
The ASE newsfragment gives its page path as code, so lychee still finds no
broken link inside the tree.

On OpenCPMD the stress of the 40 Ry periodic water deck is almost all Pulay
stress, about 16 eV over the volume, so the cell-filter example of the ASE
how-to shrinks the 10 Angstrom cube below 3 Angstrom^3 in 50 steps, and
`test_bfgs_moves_the_cell_through_a_cell_filter` failed there, on develop as
well.
The constant-cutoff option of `docs/orgmode/howto/constant-cutoff.org` now
removes that Pulay stress.
The how-to example and the test run with it, and the test again requires the
relaxation to end below its starting energy, within 10% of the starting volume.

`prek run --all-files` passes, because the whitespace hooks skip the OpenCPMD
and GROMACS patches, whose blank context lines they broke.
Every Org page that the audit touches passes `snapper --check` at
`max_width = 80`.

## Release audit at c1a3f04b

BASE is develop at `c1a3f04b04b5222c111254269a4adef2b80ea30a`.

The embedding how-to now ties the C ABI entry paths to status and error handling
(`CPMDCResult`, `cpmdc_last_error`), orbital keys between steps, rgpot's
`CPMDPot`, and the i-PI drivers `cpmdc-ipi` / `cpmdc-ipi-c`, with pointers to
the C ABI reference, wavefunction-state explanation, socket how-to, environment
variables, and the eOn tutorial.
`cpmd-embedding-docs-coverage` requires both driver names and the error terms
above.

`.lychee.toml` excludes `https://doi.org/` links through a regex checked by
`lychee-toml-excludes`, and accepts only `2xx` and `429` responses on URLs that
are checked.
The documentation workflow runs `pixi run -e docs lychee`, the same source link
check as contributors, before `pixi r docbld`.

`explanation/md-engines.org` had a duplicated Org heading before its references
list; that duplicate is removed.

Verified on this tree:

- `pixi run -e docs docbld` with `warningiserror = true`
- `pixi run test-stub` (full default Meson suite)
- `meson test -C build --suite docs`
- `pixi run -e docs lychee` (lychee 0.24.2) over README, `docs/orgmode`, and
  news fragments (122 links, 9 excluded, 0 errors)

Topics already documented elsewhere and matching the code at BASE:

- Embedding API contracts in `howto/embedding.org` and `reference/c-abi.org`
- i-PI drivers in `howto/socket-drivers.org` and `python/cpmdc/ipi.py`;
  `cpmdc-ipi-c` calls
  `cpmdc_session_calculate_au()`, and `cpmdc-ipi` uses `Session.energy_forces()`
  on the C ABI force entry points
- Restart file library in `reference/c-abi.org` and `howto/embedding.org`
- Orbital keys and extrapolation in
  `reference/c-abi.org`, `explanation/wavefunction-state.org`, and
  `howto/extrapolate-orbitals.org`
- Error codes in `reference/c-abi.org`, `reference/python.org`, and
  `howto/troubleshooting.org`
- rgpot `CPMDPot` in `tutorials/eon-rgpot.org`, `reference/environment.org`, and
  the glossary

Remaining: constant-cutoff NPT methodology citations (Bernasconi et al. and
related papers) were checked as written; excluded from lychee HTTP checks
because publishers block automated HEAD.
No cpmdc-specific method paper is cited beyond `CITATION.cff` and third-party
CPMD references.

## Damped electronic dynamics

The documentation gaps ranked above are closed.
Method work already built or still in flight is left out of this choice: the
CSVR ionic thermostat, Nose-Hoover chains, NPT water, XL-BOMD, restart
extrapolation, the GROMACS-style hunt, ASE charge precedence, and ASE calculator
parity.
Periodic Gaussian embedding is already in this tree.
The highest remaining gap that stays off unless a host calls it is damped
electronic dynamics.
This change builds that step as `libcpmdc_damp`.
A session evaluation does not call it, so default energies and forces stay the
same.
The update is the damped Verlet step Quantum ESPRESSO uses when
`electron_dynamics` is `damp`.
`friction` is `electron_damping`.
Friction 0 is the undamped Verlet update.
`docs/orgmode/howto/damp.org` says when to call the step, and `docs/orgmode/reference/damp.org`
states the contract.
Status: built.

## RATTLE distance constraints

Damped electronic dynamics is built.
Thermostats and the isotropic cell rescaling barostat are in flight and are left
out of this choice.
The host-driven ionic step still has no distance constraint.
CPMD, CP2K, Quantum ESPRESSO, i-PI, ASE, LAMMPS, and GROMACS all constrain
distances when the integrator moves the ions.
This change builds that step as `libcpmdc_rattle`.
A session evaluation does not call it, so default energies and forces stay the
same.
The update is Andersen's RATTLE iteration for velocity Verlet.
The `&CPMD` keyword `RATTLE` is orthogonalization and is not read.
`docs/orgmode/howto/rattle.org` says when to call the step, and `docs/orgmode/reference/rattle.org`
states the contract.
Status: built.

## Generalized Langevin propagator

The ranked documentation gaps above are closed, and the damped electronic step
is built.
Method work already built or still in flight stays out of this choice: the CSVR
ionic thermostat, Nose-Hoover chains, NPT water, XL-BOMD, restart extrapolation,
ASE charge handling, ASE calculator parity, the isotropic stochastic cell
rescaling barostat, and the GROMACS QM/MM adapter.
The white-noise ionic step is `libcpmdc_langevin`, recorded below, and is not
this propagator.
ASE 3.30.0 exposes Langevin, Bussi, and Nose-Hoover chain modules under
`ase.md`, and it has no generalized Langevin module.
i-PI, CP2K, and LAMMPS already propagate that colored noise.
The next opt-in piece is that free-particle propagator, as `libcpmdc_gle`.
A session evaluation does not call it, so default energies and forces stay the
same.
The map is equation (15) of Ceriotti, Bussi, and Parrinello, J. Chem. Theory
Comput. 6, pages 1170 to 1180 (2010).
A velocity-Verlet host passes half the time step, their equation (14).
`docs/orgmode/howto/gle.org` says when to call it, and `docs/orgmode/reference/gle.org`
states the contract.
The method is not in the journal list of Rohit Goswami's curriculum vitae.
Status: built.

## Ionic Langevin step

The ranked documentation gaps above are closed, and the damped electronic step
is built.
Tutorial, contact information, citation instructions, the contribution
statement, and the licensing statement pass.
It does not rank integrators.
The ionic white-noise Langevin step is the propagator ASE documents as equation
23 of Vanden-Eijnden and Ciccotti, Chem. Phys. Lett. 429, 310-316 (2006).
`libcpmdc_langevin` implements that step.
It is not the generalized Langevin propagator in `libcpmdc_gle`.
A session does not call it, so a default energy and force are unchanged.
`friction` is the ASE inverse-time coefficient.
LAMMPS `fix langevin` `damp` is the reciprocal of that coefficient, because its
frictional force is `-(m/damp) v`.
GROMACS `integrator = sd` calls `tau-t` the inverse friction constant and
integrates with leap-frog, so the trajectory is not the same one.
Quantum ESPRESSO CP has no Langevin keyword.
The published Quantum ESPRESSO 7.5
INPUT_CP page for `cp.x`, namelist `&IONS`, fetched on 2026-11-29, lists `ion_dynamics`
as `none`, `sd`, `cg`, `damp`, and `verlet`.
`cg` on that page minimizes the ions by conjugate gradient.
The `qe-7.5` tag of `CPV/Doc/INPUT_CP.def` lists the same five values.
The `develop` branch of that file, fetched on 2026-11-29, lists
`ion_dynamics` as `none`, `sd`, `damp`, and `verlet`, and lists `cg` under `electron_dynamics`.
The page, the `qe-7.5` tag, and the `develop` branch do not list `langevin`.
CP2K thermostat `TYPE` defaults to `NOSE`, and the listed values are `NOSE`,
`CSVR`, `GLE`, and `AD_LANGEVIN`.
CP2K `ENSEMBLE LANGEVIN` takes `GAMMA` in fs^-1, from Ricci and Ciccotti.
The CPMD 4.3 token is `CENTROIDOFF`, an optional switch that turns the centroid
thermostat off.
The named presets are `WHITE`, `OPTIMAL`, `CPMD`, and `SMART`.
Only `CUSTOM` reads `GLE-A`.
This library does not read `GLE-A`.
CSVR remains the separate canonical velocity rescaling library.

## Ionic FIRE relaxation

The ranked documentation gaps above are closed, and the ionic Langevin step is
built.
This change does not repeat NPT water, XL-BOMD, or the cell rescaling path.
A search of `schema/inventory/cpmd_features.json` finds `OPTIMIZE GEOMETRY` and
finds no `FIRE` token.
The published Quantum ESPRESSO 7.5
INPUT_CP page for `cp.x`, namelist `&IONS`, fetched on 2026-11-29, lists `ion_dynamics`
as `none`, `sd`, `cg`, `damp`, and `verlet`.
`cg` on that page minimizes the ions by conjugate gradient.
The `qe-7.5` tag of `CPV/Doc/INPUT_CP.def` lists the same five values.
The `develop` branch of that file, fetched on 2026-11-29, lists
`ion_dynamics` as `none`, `sd`, `damp`, and `verlet`, and lists `cg` under `electron_dynamics`.
The CP2K 2026.2 release manual, fetched on 2026-11-29, lists `MOTION/GEO_OPT`
`OPTIMIZER` as `BFGS`, `LBFGS`, and `CG`, and the default is `BFGS`.
The CP2K development manual, fetched on 2026-11-29, adds `FIRE` and `FIRE2` to
that keyword, and the default stays `BFGS`.
`MOTION/CELL_OPT` `OPTIMIZER` has the same values and the same default in both
manuals.
`MOTION/SHELL_OPT` `OPTIMIZER` and the dimer `ROT_OPT` `OPTIMIZER` accept
`BFGS`, `LBFGS`, and `CG`, and the default is `BFGS`, in both manuals.
The 2026.2 manual lists `MOTION/BAND/OPTIMIZE_BAND/OPT_TYPE` as `MD` and `DIIS`,
and the default is `DIIS`.
The development manual adds `FIRE` and `FIRE2` to that keyword, and the default
stays `DIIS`.
The development manual pages show a build time of Sun, 29 Nov 2026 01:04:07
+0000.
The 2026.2 manual pages are dated 2026-07-15.
ASE FIRE2, with `use_abc` false, is the semi-implicit Euler step.
Its defaults are `dt` 0.1, `maxstep` 0.2, `dtmax` 1.0, `dtmin` 2e-3, `Nmin` 20,
`finc` 1.1, `fdec` 0.5, `astart` 0.25, and `fa` 0.99.
LAMMPS `min_style fire` publishes integrator `eulerimplicit`, `tmax` 10.0,
`tmin` 0.02, `delaystep` 20, `dtgrow` 1.1, `dtshrink` 0.5, `alpha0` 0.25, and
`alphashrink` 0.99.
The GROMACS mdp options page documents `integrator=steep` and `cg`, and a search
of that page for fire has count 0.
The i-PI core features page has the same count, 0.
Bitzek, Koskinen, Gähler, Moseler, and Gumbsch, Physical Review Letters 97
(2006) 170201, doi:10.1103/PhysRevLett.97.170201, introduced FIRE.
Guénolé, Nöhring, Vaid, Houllé, Xie, Prakash, and Bitzek, Computational
Materials Science 175 (2020), 109584, doi:10.1016/j.commatsci.2020.109584,
assess FIRE 2.0.
The half-step correction moves by 0.5 times the updated time step.
A search of Rohit Goswami's curriculum vitae for FIRE has count 0.
The same text names the nudged elastic band and d-SEAMS, which are not this
relaxation step.
`libcpmdc_fire` follows ASE FIRE2 with `use_abc` false, except that a zero
force, read from the components, drops the direction term.
ASE divides by the force norm.
A session does not call it, so a default energy and force are unchanged.
`docs/orgmode/howto/fire.org` says when to call it, and `docs/orgmode/reference/fire.org`
states the contract.
Status: built.

## Limited-memory BFGS

The ranked method sections above are built.
The open method piece still in flight is XL-BOMD.
It is not this step.
Goswami, ACS Physical Chemistry Au, published online May 20, 2026,
doi:10.1021/acsphyschemau.6c00038, uses L-BFGS for local minimization.
Equations (4) and (5) of that review are the pair, the inverse inner product,
and the scale from the newest pair.
The same review's reference 48 is Liu and Nocedal, Mathematical Programming 45
(1989), 503 to 528, doi:10.1007/BF01589116.
Goswami, Gunde, and Jónsson, Frontiers in Chemistry, May 29, 2026,
doi:10.3389/fchem.2026.1807063, use that update for dimer translation.
The CP2K trunk GEO_OPT manual, fetched in this work, sets OPTIMIZER default BFGS
and lists LBFGS as limited-memory BFGS for large systems.
The GROMACS current mdp options page names integrator `l-bfgs` as the low-memory
Broyden-Fletcher-Goldfarb-Shanno minimizer.
`libcpmdc_lbfgs` takes one such step when the host calls it.
A session does not call it, so a default energy and force are unchanged.
`docs/orgmode/howto/lbfgs.org` says when to call it, and `docs/orgmode/reference/lbfgs.org`
states the contract.
Status: built.

## Ionic BFGS relaxation

The ranked method sections above are built, including the limited-memory step.
This change does not repeat NPT water, XL-BOMD, or cell rescaling.
A search of the deck renderer finds a `BFGS` line and an `LBFGS` line.
Rendering either line does not call this library.
`libcpmdc_bfgs` is a separate static archive.
A session does not call it, so a default energy and force are unchanged.
ASE 3.30.0 `BFGS` stores the initial Hessian as `alpha` times the identity.
The default `alpha` is 70 and the default `maxstep` is 0.2.
The rank-two update is skipped when the largest absolute component of the
displacement is strictly below 1e-7.
The step is -V((V^T g)/|omega|) and scales the whole step when the largest
per-atom length is at least `maxstep`.
The CP2K trunk `MOTION/GEO_OPT` page, fetched on 2026-11-29, defaults
`OPTIMIZER` to `BFGS`.
The values are `BFGS`, `LBFGS`, `CG`, `FIRE`, and `FIRE2`.
That page says `BFGS` diagonalizes a full Hessian and suits small systems.
The `BFGS` subsection fetched the same day defaults `METHOD` to `INVERSE`.
`INVERSE` updates the inverse and does not diagonalize.
`DIRECT` updates the Hessian.
`TRUST_RADIUS` defaults to 2.50000000E-001 angstrom.
`USE_MODEL_HESSIAN` defaults to true.
This library follows the ASE diagonalization step, not that inverse update.
The Quantum ESPRESSO INPUT_CP page, fetched on 2026-11-29, lists `ion_dynamics`
as `none`, `sd`, `cg`, `damp`, and `verlet`.
A search of that page for bfgs has count 0.
The INPUT_PW page fetched the same day defaults `ion_dynamics` to `bfgs` for
`calculation` `relax`, and that algorithm uses a trust radius.
The LAMMPS `min_style` page, fetched on 2026-11-29, lists `cg`, `hftn`, `sd`,
`quickmin`, `fire`, `spin`, `spin/cg`, and `spin/lbfgs`.
The default is `cg`.
That page has no `bfgs` style.
The GROMACS 2026.4 energy minimization page lists steepest descent, conjugate
gradients, and l-bfgs.
It says the original BFGS memory grows with the square of the particle count, so
GROMACS uses L-BFGS.
The i-PI input tags, fetched on 2026-11-29, list optimizer `mode` as `sd`, `cg`,
`bfgs`, `bfgstrm`, `lbfgs`, and `damped_bfgs`, and the default is `lbfgs`.
The `bfgs` value there is an inverse Hessian, and `bfgstrm` carries a trust
radius.
The i-PI 3.0 article lists steepest descent, conjugate gradient, L-BFGS, and
trust radius BFGS.
Rohit Goswami, AIP Advances 15, 085210 (2025), doi:10.1063/5.0283639,
arXiv:2505.13621, compares conjugate gradient with L-BFGS for dimer rotation on
500 molecular systems.
The University of Iceland IRIS record, fetched on 2026-11-29, is that paper.
The comparison is not this ionic step.
`docs/orgmode/howto/bfgs.org` says when to call the step, and `docs/orgmode/reference/bfgs.org`
states the contract.
Status: built.

## Ionic conjugate gradient

The ranked method sections above are built, including the full-matrix BFGS step.
This change does not repeat NPT water, XL-BOMD, or cell rescaling.
The open method piece on develop is XL-BOMD.
It is not this step.
ASE 3.30.0 `ase.optimize.__all__` lists `MDMin`, `FIRE`, `FIRE2`, `LBFGS`,
`LBFGSLineSearch`, `BFGSLineSearch`, `BFGS`, `GoodOldQuasiNewton`,
`QuasiNewton`, `GPMin`, `RFO`, `CellAwareBFGS`, `ODE12r`, and `RestartError`.
`ConjugateGradient` is absent.
`SciPyFminCG` documents a Polak-Ribiere algorithm and calls
`scipy.optimize.fmin_cg`.
`pixi.lock` records SciPy 1.18.0 and 1.18.1.
The default pixi environment on linux-64 installs SciPy 1.18.1 for Python 3.14.
Printing `scipy.__version__` from that environment produced 1.18.1.
SciPy 1.11.4
`scipy/optimize/_optimize.py` and the installed 1.18.1 copy of that file both set `deltak` to `gfk` dotted with itself, `yk` to `gfkp1 - gfk`, `beta_k`
to `max(0, yk dot gfkp1 / deltak)`, and the next direction to
`-gfkp1 + beta_k * pk`.
That `fmin_cg` path line-searches.
The ASE SciPy optimizer signature defaults `alpha` to 70.0 and stores it as
`H0`.
The LAMMPS
`min_style` page, fetched on 2026-11-29, says style `cg` is the Polak-Ribiere conjugate gradient, and the default block is `min_style cg`.
The i-PI `CGOptimizer`, fetched on 2026-11-29, is Polak-Ribiere and then calls a
Brent line search.
The CP2K trunk `MOTION/GEO_OPT` page, fetched on 2026-11-29, defaults
`OPTIMIZER` to `BFGS`.
The values are `BFGS`, `LBFGS`, `CG`, `FIRE`, and `FIRE2`.
`CG` there is conjugate gradients with a line search.
The Quantum ESPRESSO INPUT_CP page, fetched on 2026-11-29, lists `ion_dynamics`
as `none`, `sd`, `cg`, `damp`, and `verlet`.
A search of that page for bfgs has count 0.
A search of that page for langevin has count 0.
The GROMACS energy minimization page, fetched on 2026-11-29, says conjugate
gradient is slower than steepest descent early and more efficient near the
minimum, and that its parameters match steepest descent.
It does not print a Polak-Ribiere quotient.
Rohit Goswami, AIP Advances 15, 085210 (2025), doi:10.1063/5.0283639,
arXiv:2505.13621, compares conjugate gradient with L-BFGS for dimer rotation on
500 molecular systems.
The abstract says CG offers higher overall robustness than L-BFGS in that set.
The comparison is the dimer rotator, not this ionic step.
`libcpmdc_cg` takes one Polak-Ribiere+ step when the host calls it.
A session does not call it, so a default energy and force are unchanged.
`docs/orgmode/howto/cg.org` says when to call the step, and `docs/orgmode/reference/cg.org`
states the contract.
Status: built.

## Steepest descent

The ranked method sections above are built, including full-matrix BFGS and the
Polak-Ribiere+ conjugate gradient step.
This change does not repeat NPT water, XL-BOMD, or cell rescaling.
A search of the deck renderer finds a `STEEPEST DESCENT` line.
Rendering that line does not call this library.
`libcpmdc_steep` is a separate static archive.
A session does not call it, so a default energy and force are unchanged.
The GROMACS 2026.4 energy minimization page, fetched on 2026-11-29, writes
equation (120).
The trial is the position plus the force times `h_n`, divided by the largest
scalar force on any atom.
The page multiplies `h` by 1.2 when the trial energy is lower and by 0.2 when it
is not.
The same release's `do_steep` source, `minimize.cpp` at tag v2026.4, multiplies
`ustep` by 1.2 after an accepted trial and by 0.5 when the trial energy is not
lower.
`stepsize` is `ustep` divided by `fmax`.
`fmax` is the square root of the largest per-atom sum of squared force
components.
The source treats the step as converged when `fmax` is below `em_tol`.
The manual compares the largest absolute force component with that tolerance.
The mdp page of that release defaults `emtol` to 10.0 kJ mol^-1 nm^-1 and
`emstep` to 0.01 nm.
The library takes the caller's maximum displacement and the caller's two
factors.
A host that wants the source passes 1.2 and 0.5.
A host that wants the manual passes 0.2 as the rejected factor.
The library does not stop on `emtol`, and it does not freeze atoms.
The Quantum ESPRESSO 7.5 INPUT_CP page lists `ion_dynamics` as `none`, `sd`,
`cg`, `damp`, and `verlet`.
`sd` on that page minimizes the ionic configuration.
The page does not state this maximum-displacement update.
The LAMMPS release page dated 13Nov2026 describes `min_style sd` as steepest
descent whose search direction is the downhill force.
That line search is not this call.
The CP2K trunk `MOTION/GEO_OPT` page, last updated Sun, 29 Nov 2026 01:04:07
+0000, defaults `OPTIMIZER` to `BFGS`.
The values are `BFGS`, `LBFGS`, `CG`, `FIRE`, and `FIRE2`.
That list has no steepest-descent value.
ASE 3.30.0 has no steepest-descent module under `ase.optimize`.
A search of `ase.optimize` for steepest has count 0.
The same search of the ASE 3.30.0 package finds steepest outside that module, in
`ase/dft/wannier.py`, `ase/calculators/gromacs.py`,
`ase/test/calculator/gpaw_/test_wannier.py`, and `ase/test/testdata/vasp/OUTCAR_example_1`.
The i-PI `SDOptimizer` normalizes the whole force vector and runs a Brent line
search.
That direction is not the per-atom `fmax` used here.
A search of arXiv 2505.13621, Rohit Goswami, for steep has count 0.
That record is a saddle-search comparison and is not this ionic step.
`docs/orgmode/howto/steep.org` says when to call the step, and `docs/orgmode/reference/steep.org`
states the contract.
Status: built.

## Fixed-cell ionic BAOAB

Ranked gaps in this file are closed, and the ionic relaxation steps that were
still open are separate kits.
The drop-in that ASE and LAMMPS already ship, and that this tree did not, is the
fixed-cell BAOAB Langevin step.
ASE 3.30.0 `LangevinBAOAB` (the installed module is 19959 bytes) integrates ions
with half kick, half drift, one exact Ornstein-Uhlenbeck step, half drift, and a
closing half kick.
It also moves the cell when `externalstress` is set.
This library does not move the cell.
For one trial velocity the ASE prefactor and the velocity form of the same
update differed by 0.
Leimkuhler and Matthews, J. Chem. Phys. 138, 174102 (2013),
doi:10.1063/1.4802990, name that splitting BAOAB and show that a repeated letter
is a half step.
The same paper's harmonic configurational average is exact.
LAMMPS `fix baoab` was added in version 4Jul2026.
The fetched page is 59908 bytes and contains the same ionic sub-steps, with
friction the reciprocal of `damp`.
Its `zero` keyword is not implemented here.
The fetched GROMACS mdp options page is 447356 bytes and the baoab count is 0.
The fetched PDF at research.rgoswami.me/cv/RG_CV_Full.pdf is 994754 bytes.
pdftotext 24.02.0 wrote 54063 bytes of text from that file.
A search of that text for baoab has count 0.
A search of that text for langevin has count 0.
`libcpmdc_langevin` remains the Vanden-Eijnden and Ciccotti half-step map.
A session does not call `libcpmdc_baoab`, so a default energy and force are
unchanged.
With time step 0.5, mass 2, a first force component 4, and a closing force
component -2, a zero-friction step leaves the position component at 0.75 and the
velocity component at 1.25.
`docs/orgmode/howto/baoab.org` says when to call the step, and `docs/orgmode/reference/baoab.org`
states the contract.
Status: built.

## Two-body DFT-D3(BJ)

Ranked gaps in this file are closed.
The ionic steps, the cell rescaling path, and the kits for occupations,
charged-cell corrections, and vibrations are separate work.
The drop-in that ASE and CP2K already use, and that this tree did not evaluate,
is the two-body Grimme DFT-D3 term with Becke-Johnson damping.
Rohit Goswami, arXiv:2505.13621, doi:10.1063/5.0283639, compares dimer rotation
optimizers.
That paper is not a dispersion correction, and the ionic steps it discusses are
already in this tree.
Grimme, Antony, Ehrlich, and Krieg, J. Chem. Phys. 132, 154104 (2010),
doi:10.1063/1.3382344, define the two-body D3 energy.
Grimme, Ehrlich, and Goerigk, J. Comput. Chem. 32, 1456 (2011),
doi:10.1002/jcc.21759, replace the zero damping with the rational form.
The opened Bonn table lists PBE as s6 1.000, a1 0.4289, s8 0.7875, and a2
4.4407, and PBE0 as s6 1.000, a1 0.4145, s8 1.2177, and a2 4.8593.
ASE 3.30.0 `ase.calculators.dftd3.DFTD3` runs an external program.
Its default damping is zero, its default three-body flag is false, and its
default two-body cutoff is 95 Bohr.
The opened CP2K pair-potential page defaults `TYPE` to `DFTD3(BJ)`.
This library evaluates the two-body rational term for atomic numbers 1, 6, 7,
and 8.
It does not evaluate the three-body ATM term.
A session does not call `libcpmdc_d3`, so a default energy and force are
unchanged.
The cluster water session energy stays 0.0021689563713000546 Hartree.
Two hydrogen atoms 4 Bohr apart, with the PBE row, a cutoff of 50 Bohr, and a
width of 0, give -1.9917983832575575e-04 Hartree.
`docs/orgmode/howto/d3.org` says when to call the correction, and `docs/orgmode/reference/d3.org`
states the contract.
Status: built.

## Radial distribution histogram

Ranked gaps in this file are closed.
Ionic dynamics, ionic relaxation, electronic occupations, charged-cell
corrections, and vibrations are separate kits.
The two-body D3 term is built.
The drop-in that ASE, LAMMPS, and GROMACS already expose, and that this tree did
not, is a host-callable three-dimensional g(r).
It is an observable.
A session does not call it, so a default energy and force stay unchanged.
The LAMMPS source `src/compute_rdf.cpp` at develop commit
30020142e47377840fdf72d83053f1c01926c12f is 14023 bytes.
Its URL is
https://github.com/lammps/lammps/blob/30020142e47377840fdf72d83053f1c01926c12f/src/compute_rdf.cpp.
Its three-dimensional branch sets the bin width to
cutoff/nbin, the bin coordinate to (i+0.5)*delr, and the bin index to the truncation of r/delr.
The shell factor is 4*pi/(3*volume) times the difference of the cubed edges.
For a non-reversed pair the normalization is the other count minus
duplicates/icount, and g(r) divides the ordered counts by that factor, the
shell, and the center count.
The coordination sum adds g(r) times the shell times that factor.
The fetched LAMMPS compute rdf page is 54232 bytes.
ASE 3.30.0 `ase/geometry/rdf.py` is 6914 bytes.
It divides by N*rho with rho = N/V for one species, and it bins with numpy.ceil.
On the ASE H2 molecule, `ase.geometry.rdf.get_volume_estimate` returns
10.948664.
That value is passed as `volume=` because the cell is zero.
`get_rdf` raises `VolumeNotDefined` without it.
With cutoff 2 and 5 bins, that function's g(r) in bin 1 is 2.9171886091277064
and this library returns 5.834377218255413.
The ratio is 2, which is N/(N-1) for two atoms.
The bond length 0.737166 is not on a bin edge, so the bin index matches.
A distance equal to the bin width is bin 1 here and the first returned ASE bin
there.
The fetched GROMACS gmx rdf page is 86456 bytes.
With `-norm rdf` the page keeps the factor N*M when the two selections are the
same, and the default bin width is 0.002 nm.
The fetched CP2K trunk MOTION page is 68980 bytes and its rdf count is 0.
The fetched CP2K trunk helium RDF page is 76666 bytes.
That section is helium only, NBIN defaults to 250, and MAXR is in angstrom.
The fetched Quantum ESPRESSO INPUT_CP page is 237930 bytes.
Its rdf count is 0 and its five radial hits are EXX and MLWF cutoffs.
The i-PI tutorials page is https://docs.ipi-code.org/tutorials.html.
Its radial count is 1, in the sentence that trajectory files can feed a radial
distribution function, and its rdf count is 0.
The fetched PDF at research.rgoswami.me/cv/RG_CV_Full.pdf is 994754 bytes.
pdftotext 24.02.0 wrote 54063 bytes of text from that file.
A search of that text for rdf has count 0.
This histogram is not taken from that CV.
`docs/orgmode/howto/rdf.org` says when to call it, and `docs/orgmode/reference/rdf.org`
states the contract.
Two atoms one length apart, an open volume of 10, a cutoff of 2, and 4 bins put
the pair in bin 2.
That bin's radius is 1.25, its g(r) is 1.0051891142646021, its coordination is
1, and its ordered count is 2.
Status: built.

## Climbing-image band force

Ranked gaps in this file are closed.
Ionic relaxation, the fixed-cell BAOAB step, and the thermostats named above are
built.
The NPT water benchmark is built in
`docs/orgmode/explanation/pbe-water-density.org`, `docs/orgmode/explanation/constant-cutoff-npt.org`,
and `bench/constant_cutoff_npt.py`.
XL-BOMD orbital propagation is still open.
Fermi-Dirac occupations, the Makov-Payne correction, and finite-difference
vibrations are left out of this choice.
The two-body Becke-Johnson dispersion is already built.
The drop-in that ASE and LAMMPS already ship, and that this tree did not, is the
climbing-image band force of one interior image.
Goswami, Gunde, and Jónsson, Frontiers in Chemistry 14 (2026),
doi:10.3389/fchem.2026.1807063, write that force as equations 4 to 8 of arXiv
2601.12630.
The fetched Frontiers page has the title Enhanced climbing image nudged elastic
band method with Hessian eigenmode alignment.
The fetched ar5iv HTML of that record is 370421 bytes.
Equation 4 is the sum of the perpendicular true force and the parallel spring.
Equation 5 removes the parallel part of the true force.
Equation 6 is one spring constant times the difference of the two gap lengths.
Equation 7 is the three-branch improved tangent, and only its otherwise branch
is a weighted average.
Equation 8 inverts the parallel part for the climbing image.
The same record says the OptBench setup uses no energy-weighted springs and a
fixed spring constant of 5.
This library does not apply energy-weighted springs.
The host passes the two spring constants it wants.
Equal constants reduce the spring to equation 6.
Images at 1e308 and -1e308 with spring constants 1e308 make a gap length times
its constant non-finite, and the call returns -1.
Henkelman and Jónsson, J. Chem. Phys. 113, 9978 (2000), doi:10.1063/1.1323224,
is the improved tangent.
The publisher URL returned HTTP 403.
The fetched author PDF is 403733 bytes.
pdftotext of that file shows volume 113, number 22, 8 December 2000, and the
page 9978.
Henkelman, Uberuaga, and Jónsson, J. Chem. Phys. 113, 9901 (2000),
doi:10.1063/1.1329672, is the climbing image.
That publisher URL also returned HTTP 403.
The fetched author PDF is 60823 bytes.
pdftotext of that file shows the same journal issue and the page 9901.
ASE 3.30.0 NEB defaults to method improvedtangent.
The installed ase/mep/neb.py is 47459 bytes.
A call with images at 0, 1, and 3, energies 0, 1, and 2, a true force component
of -4, and both spring constants 2 returned 2.
The same call with climbing returned 4.
An unequal-spring call with constants 1 and 3 differed from this library in one
component by 2.220446049250313e-16.
LAMMPS fix neb defaults to parallel neigh and perp 0.0.
The fetched page is 65694 bytes.
The neigh spring is one constant times the difference of the gap lengths.
The ideal and equal modes, the perpendicular kink spring, and the end-replica
terms are not implemented.
The fetched GROMACS mdp options page is 447356 bytes.
The neb count is 0, the nudged count is 0, and the elastic band count is 0.
A session does not call libcpmdc_neb, so a default energy and force are
unchanged.
docs/orgmode/howto/neb.org says when to call the projection, and docs/orgmode/reference/neb.org
states the contract.
Status: built.
