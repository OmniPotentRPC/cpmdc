#include "cpmdc_params.h"
#include "cpmdc_features.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned char *slurp(const char *p, size_t *n) {
  FILE *f = fopen(p, "rb");
  if (!f) return NULL;
  fseek(f, 0, SEEK_END);
  long L = ftell(f);
  rewind(f);
  if (L <= 0 || L > (16 << 20)) {
    fclose(f);
    return NULL;
  }
  unsigned char *b = malloc((size_t)L);
  *n = fread(b, 1, (size_t)L, f);
  fclose(f);
  return b;
}

static int render_deck_file(const char *bin, char *deck, size_t deck_size) {
  size_t sz = 0;
  unsigned char *msg = slurp(bin, &sz);
  if (!msg) {
    fprintf(stderr, "missing %s\n", bin);
    return -1;
  }
  struct capn arena;
  CPMDParams_ptr root;
  int rc = cpmdc_params_root(msg, sz, &arena, &root);
  if (rc == 0) {
    rc = cpmdc_params_render_input_deck(root, deck, deck_size);
    cpmdc_params_release(&arena);
  }
  free(msg);
  return rc;
}

static int check_deck(const char *bin, const char **need, int nneed) {
  char deck[CPMDC_BLOCKS];
  if (render_deck_file(bin, deck, sizeof(deck)) != 0)
    return -1;
  for (int i = 0; i < nneed; ++i) {
    if (!strstr(deck, need[i])) {
      fprintf(stderr, "missing token [%s] in deck from %s\n", need[i], bin);
      fprintf(stderr, "--- deck ---\n%s\n", deck);
      return -1;
    }
  }
  return 0;
}

/* KLEINMAN-BYLANDER is an option of the *file line. CPMD ignores it on the
 * LMAX line, so every occurrence must sit on a line that starts with '*'. */
static int check_kb_on_star_line(const char *bin) {
  char deck[CPMDC_BLOCKS];
  if (render_deck_file(bin, deck, sizeof(deck)) != 0)
    return -1;
  int seen = 0;
  for (const char *hit = strstr(deck, "KLEINMAN-BYLANDER"); hit;
       hit = strstr(hit + 1, "KLEINMAN-BYLANDER")) {
    const char *line = hit;
    while (line > deck && line[-1] != '\n')
      --line;
    if (*line != '*') {
      fprintf(stderr, "KLEINMAN-BYLANDER off the *file line in %s\n", bin);
      fprintf(stderr, "--- deck ---\n%s\n", deck);
      return -1;
    }
    ++seen;
  }
  return seen > 0 ? 0 : -1;
}

static int check_render_fails(const char *bin) {
  char deck[CPMDC_BLOCKS];
  if (render_deck_file(bin, deck, sizeof(deck)) == 0) {
    fprintf(stderr, "expected render failure from %s\n", bin);
    fprintf(stderr, "--- deck ---\n%s\n", deck);
    return -1;
  }
  return 0;
}

struct CatalogCoverage {
  const char *feature_id;
  const char *field_name;
  const char *render_token;
};

static int starts_with(const char *s, const char *prefix) {
  return strncmp(s, prefix, strlen(prefix)) == 0;
}

static const struct CatalogCoverage cpmd_coverage[] = {
    {"catalog.cpmd.OPTIMIZE_WAVEFUNCTION", "optimizeWavefunction",
     " OPTIMIZE WAVEFUNCTION\n"},
    {"catalog.cpmd.OPTIMIZE_GEOMETRY", "optimizeGeometry",
     " OPTIMIZE GEOMETRY"},
    {"catalog.cpmd.OPTIMIZE_GEOMETRY_OPTIONS", "optimizeGeometryOptions",
     " OPTIMIZE GEOMETRY "},
    {"catalog.cpmd.OPTIMIZE_GEOMETRY_CLASSICAL", "optimizeGeometryOptions",
     " CLASSICAL"},
    {"catalog.cpmd.OPTIMIZE_GEOMETRY_XYZ", "optimizeGeometryOptions", " XYZ"},
    {"catalog.cpmd.OPTIMIZE_GEOMETRY_SAMPLE_OPTION",
     "optimizeGeometryOptions", " SAMPLE"},
    {"catalog.cpmd.OPTIMIZE_GEOMETRY_SAMPLE", "optimizeGeometrySample", "3"},
    {"catalog.cpmd.OPTIMIZE_COMBINED", "optimizeCombinedOptions",
     " OPTIMIZE COMBINED "},
    {"catalog.cpmd.OPTIMIZE_COMBINED_XYZ", "optimizeCombinedOptions", " XYZ"},
    {"catalog.cpmd.OPTIMIZE_COMBINED_SAMPLE_OPTION",
     "optimizeCombinedOptions", " SAMPLE"},
    {"catalog.cpmd.OPTIMIZE_COMBINED_SAMPLE", "optimizeCombinedSample", "4"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS", "molecularDynamics",
     " MOLECULAR DYNAMICS\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_CP", "molecularDynamicsCp",
     " MOLECULAR DYNAMICS CP\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_BO", "molecularDynamicsBo",
     " MOLECULAR DYNAMICS BO\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_EH", "molecularDynamicsEh",
     " MOLECULAR DYNAMICS EH\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_PT", "molecularDynamicsPt",
     " MOLECULAR DYNAMICS PT\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_CLASSICAL",
     "molecularDynamicsClassical", " MOLECULAR DYNAMICS CLASSICAL\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_FILE", "molecularDynamicsFile",
     " MOLECULAR DYNAMICS FILE\n"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_FILE_OPTIONS",
     "molecularDynamicsFileOptions", " MOLECULAR DYNAMICS FILE "},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_FILE_XYZ",
     "molecularDynamicsFileOptions", " XYZ"},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_FILE_NSKIP",
     "molecularDynamicsFileOptions", " NSKIP="},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_FILE_NSAMPLE",
     "molecularDynamicsFileOptions", " NSAMPLE="},
    {"catalog.cpmd.MOLECULAR_DYNAMICS_BD", "molecularDynamicsBdTrajectories",
     " MOLECULAR DYNAMICS BD\n"},
    {"catalog.cpmd.PARRINELLO_RAHMAN", "parrinelloRahmanOptions",
     " PARRINELLO-RAHMAN "},
    {"catalog.cpmd.PARRINELLO_RAHMAN_NPT", "parrinelloRahmanOptions",
     " NPT"},
    {"catalog.cpmd.PARRINELLO_RAHMAN_SHOCK", "parrinelloRahmanOptions",
     " SHOCK"},
    {"catalog.cpmd.PARRINELLO_RAHMAN_TOLKINC", "parrinelloRahmanOptions",
     " TOLKINC="},
    {"catalog.cpmd.CHEBY", "cheby", " CHEBY\n"},
    {"catalog.cpmd.CAYLEY", "cayley", " CAYLEY\n"},
    {"catalog.cpmd.RUNGE_KUTTA", "rungeKutta", " RUNGE-KUTTA\n"},
    {"catalog.cpmd.FORCEMATCH", "forceMatch", " FORCEMATCH\n"},
    {"catalog.cpmd.EMASS", "electronMass", " EMASS\n"},
    {"catalog.cpmd.TIMESTEP", "timestep", " TIMESTEP\n"},
    {"catalog.cpmd.MAXSTEP", "maxStep", " MAXSTEP\n"},
    {"catalog.cpmd.MAXITER", "maxIter", " MAXITER\n"},
    {"catalog.cpmd.CONVERGENCE_ORBITALS", "convergenceOrbitals",
     " CONVERGENCE ORBITALS\n"},
    {"catalog.cpmd.CONVERGENCE_GEOMETRY", "convergenceGeometry",
     " CONVERGENCE GEOMETRY\n"},
    {"catalog.cpmd.CONVERGENCE", "convergenceOrbitals",
     " CONVERGENCE ORBITALS\n"},
    {"catalog.cpmd.NOSE", "nose", " NOSE\n"},
    {"catalog.cpmd.NOSE_IONS", "noseIons", " NOSE IONS"},
    {"catalog.cpmd.NOSE_IONS_OPTIONS", "noseIonsOptions",
     " NOSE IONS "},
    {"catalog.cpmd.NOSE_IONS_ULTRA", "noseIonsOptions", " ULTRA"},
    {"catalog.cpmd.NOSE_IONS_MASSIVE", "noseIonsOptions", " MASSIVE"},
    {"catalog.cpmd.NOSE_IONS_CENTROIDOFF", "noseIonsOptions",
     " CENTROIDOFF"},
    {"catalog.cpmd.NOSE_IONS_T0", "noseIonsOptions", " T0"},
    {"catalog.cpmd.NOSE_ELECTRONS", "noseElectrons",
     " NOSE ELECTRONS\n"},
    {"catalog.cpmd.BERENDSEN", "berendsen", " BERENDSEN\n"},
    {"catalog.cpmd.LANGEVIN", "langevin", " LANGEVIN\n"},
    {"catalog.cpmd.ANNEALING", "annealing", " ANNEALING\n"},
    {"catalog.cpmd.QUENCH", "quench", " QUENCH\n"},
    {"catalog.cpmd.RATTLE", "rattle", " RATTLE\n"},
    {"catalog.cpmd.SHAKE", "shake", " SHAKE\n"},
    {"catalog.cpmd.CONSTRAINT", "constraint", " CONSTRAINT\n"},
    {"catalog.cpmd.TROTTER", "trotter", " TROTTER\n"},
    {"catalog.cpmd.RESTART", "restart", " RESTART\n"},
    {"catalog.cpmd.RESTART_WAVEFUNCTION", "restartWavefunction",
     " RESTART WAVEFUNCTION\n"},
    {"catalog.cpmd.TRAJECTORY", "trajectory", " TRAJECTORY\n"},
    {"catalog.cpmd.PRINT", "printOptions", " PRINT\n"},
    {"catalog.cpmd.PRINT_FORCES", "printOptions", " FORCES"},
    {"catalog.cpmd.PRINT_ON", "printOptions", " ON"},
    {"catalog.cpmd.STRUCTURE", "structureOptions", " STRUCTURE "},
    {"catalog.cpmd.STRUCTURE_BONDS", "structureOptions", " BONDS"},
    {"catalog.cpmd.STRUCTURE_ANGLES", "structureOptions", " ANGLES"},
    {"catalog.cpmd.STRUCTURE_DIHEDRALS", "structureOptions", " DIHEDRALS"},
    {"catalog.cpmd.STRUCTURE_SELECT", "structureOptions", " SELECT"},
    {"catalog.cpmd.STRUCTURE_SELECTION", "structureSelection", "1 2 3"},
    {"catalog.cpmd.STORE", "storeOptions", " STORE\n"},
    {"catalog.cpmd.STORE_WAVEFUNCTION", "storeOptions", " WAVEFUNCTION"},
    {"catalog.cpmd.GLOCALIZATION_PARAMETER", "glocalizationParameters",
     " GLOCALIZATION PARAMETERS\n"},
    {"catalog.cpmd.GLOCALIZATION_PARAMETERS", "glocalizationParameters",
     " GLOCALIZATION PARAMETERS\n"},
    {"catalog.cpmd.GLOCALIZATION_OPTIMIZATION", "glocalizationOptimization",
     " GLOCALIZATION OPTIMIZATION "},
    {"catalog.cpmd.GLOCALIZATION_OPTIMIZATION_SD", "glocalizationOptimization",
     " SD"},
    {"catalog.cpmd.GLOCALIZATION_OPTIMIZATION_INTEGRATION",
     "glocalizationOptimization", " INTEGRATION"},
    {"catalog.cpmd.GFUNCTIONAL_TYPE", "gfunctionalType",
     " GFUNCTIONAL TYPE "},
    {"catalog.cpmd.GFUNCTIONAL_TYPE_ZETANUMBER", "gfunctionalType",
     " ZETANUMBER"},
    {"catalog.cpmd.SPREAD_RSPACE", "spreadRspace", " SPREAD RSPACE="},
    {"catalog.cpmd.G_UNITARITY_OPTIONS", "gUnitarityOptions", " PIPPO "},
    {"catalog.cpmd.PIPPO", "gUnitarityOptions", " PIPPO "},
    {"catalog.cpmd.PIPPO_LAGRANGE", "gUnitarityOptions", " LAGRANGE="},
    {"catalog.cpmd.PIPPO_ORTHO", "gUnitarityOptions", " ORTHO"},
    {"catalog.cpmd.PIPPO_APPROX", "gUnitarityOptions", " APPROX"},
    {"catalog.cpmd.STEP_TUNING", "stepTuning", " STEP TUNING\n"},
    {"catalog.cpmd.G_ANTISYM", "gAntisym", " G_ANTISYM"},
    {"catalog.cpmd.G_ANTISYM_PENALTY", "gAntisymPenalty",
     " G_ANTISYM PENALTY"},
    {"catalog.cpmd.G_KICK", "gKick", " G_KICK\n"},
    {"catalog.cpmd.G_COMPLEX", "gComplex", " G_COMPLEX\n"},
    {"catalog.cpmd.G_REAL", "gReal", " G_REAL\n"},
    {"catalog.cpmd.READ_MATRIX", "readMatrix", " READ MATRIX\n"},
    {"catalog.cpmd.G_STEP", "gStepTune", " G_STEP TUNE\n"},
    {"catalog.cpmd.G_STEP_TUNE", "gStepTune", " G_STEP TUNE\n"},
    {"catalog.cpmd.GLOC_WFNOUT_REAL", "glocWfnOutOptions",
     " GLOC WFNOUT REAL"},
    {"catalog.cpmd.GLOC_WFNOUT_PARTIAL", "glocWfnOutOptions", " PARTIAL"},
    {"catalog.cpmd.GLOC_WFNOUT", "glocWfnOutOptions", " GLOC WFNOUT "},
    {"catalog.cpmd.NO_GEO_CHECK", "noGeoCheck", " NO_GEO_CHECK\n"},
    {"catalog.cpmd.BROKEN", "brokenSymmetry", " BROKEN\n"},
    {"catalog.cpmd.DISTRIBUTED_LINALG", "distributedLinalg",
     " DISTRIBUTED LINALG "},
    {"catalog.cpmd.DISTRIBUTED_LINALG_ON", "distributedLinalg",
     " DISTRIBUTED LINALG ON"},
    {"catalog.cpmd.LINALG_NEWORTHO", "linalgNewOrtho",
     " LINALG NEWORTHO "},
    {"catalog.cpmd.LINALG_NEWORTHO_OFF", "linalgNewOrtho",
     " LINALG NEWORTHO OFF"},
    {"catalog.cpmd.DISORTHO_BSIZE", "disorthoBlockSize",
     " DISORTHO_BSIZE\n"},
    {"catalog.cpmd.BLOCKSIZE_STATES", "statesBlockSize",
     " BLOCKSIZE STATES\n"},
    {"catalog.cpmd.ALLTOALL", "allToAllPrecision", " ALLTOALL "},
    {"catalog.cpmd.GSHELL", "gshell", " GSHELL\n"},
    {"catalog.cpmd.LOCAL_POTENTIAL", "localPotential",
     " LOCAL POTENTIAL\n"},
    {"catalog.cpmd.CENTER_MOLECULE_OFF", "centerMoleculeOff",
     " CENTER MOLECULE OFF\n"},
    {"catalog.cpmd.CENTER_MOLECULE_ON", "centerMoleculeOn",
     " CENTER MOLECULE ON\n"},
    {"catalog.cpmd.CENTER_MOLECULE", "centerMoleculeOn",
     " CENTER MOLECULE ON\n"},
    {"catalog.cpmd.MOLECULE_CENTER", "centerMoleculeOn",
     " CENTER MOLECULE ON\n"},
    {"catalog.cpmd.MOLECULE_ISOLATED", "isolatedMolecule",
     " ISOLATED MOLECULE\n"},
    {"catalog.cpmd.DIIS", "diis", " DIIS\n"},
    {"catalog.cpmd.ODIIS", "odiis", " ODIIS\n"},
    {"catalog.cpmd.PCG", "pcg", " PCG\n"},
    {"catalog.cpmd.DIAGONALIZATION", "diagonalization",
     " DIAGONALIZATION\n"},
    {"catalog.cpmd.FREE_ENERGY", "freeEnergy", " FREE-ENERGY\n"},
    {"catalog.cpmd.FREE_ENERGY_FUNCTIONAL", "freeEnergy",
     " FREE-ENERGY\n"},
    {"catalog.cpmd.INTERFACE", "interface", " INTERFACE\n"},
    {"catalog.cpmd.QMMM", "qmmm", " QMMM\n"},
    {"catalog.cpmd.BICANONICAL_ENSEMBLE", "bicanonicalEnsemble",
     " BICANONICAL ENSEMBLE\n"},
    {"catalog.cpmd.CDFT", "cdft", " CDFT"},
    {"catalog.cpmd.CDFT_OPTIONS", "cdftOptions", " CDFT "},
    {"catalog.cpmd.CDFT_ALL", "cdftOptions", " CDFT ALL"},
    {"catalog.cpmd.CDFT_NEWTON", "cdftOptions", " NEWTON"},
    {"catalog.cpmd.CDFT_HDA", "cdftOptions", " HDA"},
    {"catalog.cpmd.CDFT_PROJECT", "cdftOptions", " PROJECT"},
    {"catalog.cpmd.CDFT_AUTO", "cdftOptions", " AUTO"},
    {"catalog.cpmd.CDFT_NOCCOR", "cdftOptions", " NOCCOR"},
    {"catalog.cpmd.CDFT_RESWF", "cdftOptions", " RESWF"},
    {"catalog.cpmd.CDFT_PHIOUT", "cdftOptions", " PHIOUT"},
    {"catalog.cpmd.CDFT_PAYLOAD", "cdftPayload", "1.0 2.0 0.3 0.4 50"},
    {"catalog.cpmd.CDFT_HDA_PAYLOAD", "cdftHdaPayload", "3.0 4.0"},
    {"catalog.cpmd.VGFACTOR", "vgfactor", " VGFACTOR\n"},
    {"catalog.cpmd.VMIRROR", "vMirror", " VMIRROR\n"},
    {"catalog.cpmd.COMBINE_SYSTEMS", "combineSystemsOptions",
     " COMBINE SYSTEMS "},
    {"catalog.cpmd.COMBINE_SYSTEMS_REFLECT", "combineSystemsOptions",
     " REFLECT"},
    {"catalog.cpmd.COMBINE_SYSTEMS_SAB", "combineSystemsOptions", " SAB"},
    {"catalog.cpmd.COMBINE_SYSTEMS_NONORTH", "combineSystemsOptions",
     " NONORTH"},
    {"catalog.cpmd.COMBINE_SYSTEMS_PAYLOAD", "combineSystemsPayload",
     "1 2 3 4 4 0.25"},
    {"catalog.cpmd.COMBINE_SYSTEMS_SAB_PAYLOAD",
     "combineSystemsSabPayload", "5 6"},
    {"catalog.cpmd.KSHAM", "kshamOptions", " KSHAM "},
    {"catalog.cpmd.KSHAM_MATRIX", "kshamOptions", " KSHAM MATRIX"},
    {"catalog.cpmd.KSHAM_ROUT", "kshamOptions", " ROUT"},
    {"catalog.cpmd.KSHAM_PAYLOAD", "kshamPayload", "7 8"},
    {"catalog.cpmd.CZONES", "czonesSet", " CZONES SET\n"},
    {"catalog.cpmd.WOUT", "woutOptions", " WOUT "},
    {"catalog.cpmd.WOUT_SLICE", "woutOptions", " WOUT SLICE"},
    {"catalog.cpmd.WOUT_PAYLOAD", "woutPayload", "0.25 10"},
    {"catalog.cpmd.XFMQC", "xfmqcTrajectories", " XFMQC\n"},
    {"catalog.cpmd.DEBUG", "debugOptions", " DEBUG "},
    {"catalog.cpmd.DEBUG_CODE", "debugOptions", " DEBUG CODE "},
    {"catalog.cpmd.DEBUG_MEMORY", "debugOptions", " DEBUG CODE MEMORY "},
    {"catalog.cpmd.DEBUG_FILEOPEN", "debugOptions",
     " DEBUG CODE MEMORY FILEOPEN "},
    {"catalog.cpmd.DEBUG_FORCES", "debugOptions",
     " DEBUG CODE MEMORY FILEOPEN FORCES "},
    {"catalog.cpmd.DEBUG_NOACC", "debugOptions",
     " DEBUG CODE MEMORY FILEOPEN FORCES NOACC "},
    {"catalog.cpmd.DEBUG_HUBBARD", "debugOptions", " HUBBARD"},
    {"catalog.cpmd.KOHN_SHAM_ENERGIES", "kohnShamEnergiesOptions",
     " KOHN-SHAM ENERGIES "},
    {"catalog.cpmd.KOHN_SHAM_ENERGIES_NOWAVEFUNCTION",
     "kohnShamEnergiesOptions", " NOWAVEFUNCTION"},
    {"catalog.cpmd.KOHN_SHAM_ENERGIES_COUNT", "kohnShamEnergiesCount", "6"},
    {"catalog.cpmd.SURFACE_HOPPING", "surfaceHoppingOptions",
     " SURFACE HOPPING "},
    {"catalog.cpmd.SURFACE_HOPPING_NEW", "surfaceHoppingOptions", " NEW"},
    {"catalog.cpmd.SURFACE_HOPPING_RESTART", "surfaceHoppingOptions",
     " RESTART"},
    {"catalog.cpmd.SURFACE_HOPPING_SHIFT", "surfaceHoppingOptions",
     " SHIFT=0.25"},
    {"catalog.cpmd.ROKS", "roksOptions", " ROKS "},
    {"catalog.cpmd.ROKS_LOCALIZED", "roksOptions", " ROKS TRIPLET LOCALIZED"},
    {"catalog.cpmd.ROKS_TRIPLET", "roksOptions", " TRIPLET"},
    {"catalog.cpmd.ROKS_EXPERT", "roksExpertPayload",
     " ROKS TRIPLET LOCALIZED EXPERT"},
    {"catalog.cpmd.ROKS_EXPERT_PAYLOAD", "roksExpertPayload",
     "1 2 3 4 5 6 7 8 9 10 11 12"},
    {"catalog.cpmd.PATH_SAMPLING", "pathSampling", " PATH SAMPLING\n"},
    {"catalog.cpmd.FIXRHO_UPWFN", "fixrhoUpwfnOptions", " FIXRHO UPWFN "},
    {"catalog.cpmd.FIXRHO_UPWFN_PCG", "fixrhoUpwfnOptions", " PCG"},
    {"catalog.cpmd.FIXRHO_VECT", "fixrhoVectors", " FIXRHO VECT\n"},
    {"catalog.cpmd.FIXRHO_LOOP", "fixrhoLoop", " FIXRHO LOOP\n"},
    {"catalog.cpmd.FIXRHO_WFTOL", "fixrhoWftol", " FIXRHO WFTOL\n"},
    {"catalog.cpmd.BOGOLIUBOV_CORRECTION", "bogoliubovCorrection",
     " BOGOLIUBOV CORRECTION "},
    {"catalog.cpmd.BOGOLIUBOV_CORRECTION_OFF", "bogoliubovCorrection",
     " BOGOLIUBOV CORRECTION OFF"},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS", "vibrationalAnalysisOptions",
     " VIBRATIONAL ANALYSIS "},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS_LR", "vibrationalAnalysisOptions",
     " LR"},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS_IN", "vibrationalAnalysisOptions",
     " IN"},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS_ACLIMAX",
     "vibrationalAnalysisOptions", " ACLIMAX"},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS_GAUSS",
     "vibrationalAnalysisOptions", " GAUSS"},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS_SAMPLE",
     "vibrationalAnalysisSample", "9"},
    {"catalog.cpmd.VIBRATIONAL_ANALYSIS_MODE", "vibrationalAnalysisMode",
     "MODE=3"},
    {"catalog.cpmd.ELECTRONIC_SPECTRA", "electronicSpectra",
     " ELECTRONIC SPECTRA\n"},
    {"catalog.cpmd.SPIN_ORBIT_COUPLING", "spinOrbitCouplingStates",
     " SPIN-ORBIT COUPLING\n"},
    {"catalog.cpmd.SOC", "spinOrbitCouplingStates",
     " SPIN-ORBIT COUPLING\n"},
    {"catalog.cpmd.PROPAGATION_SPECTRA", "propagationSpectra",
     " PROPAGATION SPECTRA\n"},
    {"catalog.cpmd.PROPAGATION_DISTRUB", "propagationDistrub",
     " PROPAGATION DISTRUB\n"},
    {"catalog.cpmd.GAUGEPULSE", "gaugePulse", " GAUGEPULSE\n"},
    {"catalog.cpmd.GAUGEFIELD", "gaugeFieldFrequency", " GAUGEFIELD\n"},
    {"catalog.cpmd.NACV", "nacv", " NACV\n"},
    {"catalog.cpmd.ORBITAL_HARDNESS", "orbitalHardnessOptions",
     " ORBITAL HARDNESS "},
    {"catalog.cpmd.ORBITAL_HARDNESS_LR", "orbitalHardnessOptions", " LR"},
    {"catalog.cpmd.PATH_INTEGRAL", "pathIntegral", " PATH INTEGRAL\n"},
    {"catalog.cpmd.PATH_MINIMIZATION", "pathMinimization",
     " PATH MINIMIZATION\n"},
    {"catalog.cpmd.LANGEVIN_OPTIONS", "langevinOptions", " LANGEVIN "},
    {"catalog.cpmd.LANGEVIN_CPMD", "langevinOptions", " LANGEVIN CPMD"},
    {"catalog.cpmd.LANGEVIN_OPTIMAL", "langevinOptions", " OPTIMAL"},
    {"catalog.cpmd.LANGEVIN_SMART", "langevinOptions", " SMART"},
    {"catalog.cpmd.LANGEVIN_CUSTOM", "langevinOptions", " CUSTOM"},
    {"catalog.cpmd.LANGEVIN_MOVECM", "langevinOptions", " MOVECM"},
    {"catalog.cpmd.LANGEVIN_CENTROIDOFF", "langevinOptions",
     " CENTROIDOFF"},
    {"catalog.cpmd.LANGEVIN_PARAMETER", "langevinParameter", "0.02"},
    {"catalog.cpmd.QMMMEASY", "qmmmEasy", " QMMMEASY\n"},
    {"catalog.cpmd.INTERFACE_OPTIONS", "interfaceOptions", " INTERFACE "},
    {"catalog.cpmd.INTERFACE_GMX", "interfaceOptions", " INTERFACE GMX"},
    {"catalog.cpmd.INTERFACE_IPHIGENIE", "interfaceOptions", " IPHIGENIE"},
    {"catalog.cpmd.INTERFACE_ESP", "interfaceOptions", " ESP"},
    {"catalog.cpmd.INTERFACE_PCGFIRST", "interfaceOptions", " PCGFIRST"},
    {"catalog.cpmd.TROTTER_FACTOR", "trotterFactorCount",
     " TROTTER FACTOR=2\n"},
    {"catalog.cpmd.TROTTER_FACTOR_PAYLOAD", "trotterFactorPayload",
     "0.1 0.2"},
    {"catalog.cpmd.TROTTER_FACTORIZATION", "trotterFactorization",
     " TROTTER FACTORIZATION\n"},
    {"catalog.cpmd.TROTTER_FACTORIZATION_OFF", "trotterFactorizationOff",
     " TROTTER FACTORIZATION OFF\n"},
    {"catalog.cpmd.LINEAR_RESPONSE", "linearResponse",
     " LINEAR RESPONSE\n"},
    {"catalog.cpmd.HARMONIC_REFERENCE", "harmonicReference",
     " HARMONIC REFERENCE "},
    {"catalog.cpmd.HARMONIC_REFERENCE_SYSTEM", "harmonicReference",
     " HARMONIC REFERENCE "},
    {"catalog.cpmd.HARMONIC_REFERENCE_OFF", "harmonicReference",
     " HARMONIC REFERENCE OFF"},
    {"catalog.cpmd.SCALED_MASSES", "scaledMasses", " SCALED MASSES "},
    {"catalog.cpmd.SCALED_MASSES_OFF", "scaledMasses",
     " SCALED MASSES OFF"},
    {"catalog.cpmd.TDDFT", "tddft", " TDDFT\n"},
    {"catalog.cpmd.LOCAL_SPIN_DENSITY", "lsd", " LSD\n"},
    {"catalog.cpmd.SSIC", "ssic", " SSIC\n"},
    {"catalog.cpmd.NONORTHOGONAL_ORBITALS", "nonorthogonalOrbitalsOptions",
     " NONORTHOGONAL ORBITALS "},
    {"catalog.cpmd.NONORTHOGONAL_ORBITALS_ON",
     "nonorthogonalOrbitalsOptions", " NONORTHOGONAL ORBITALS ON"},
    {"catalog.cpmd.NONORTHOGONAL_ORBITALS_LIMIT",
     "nonorthogonalOrbitalsLimit", "1e-06"},
    {"catalog.cpmd.LANCZOS_DIAGONALIZATION", "lanczosDiagonalizationOptions",
     " LANCZOS DIAGONALIZATION "},
    {"catalog.cpmd.LANCZOS_ALL", "lanczosDiagonalizationOptions", " ALL"},
    {"catalog.cpmd.LANCZOS_NEW", "lanczosDiagonalizationOptions", " NEW"},
    {"catalog.cpmd.LANCZOS_PERIODIC", "lanczosDiagonalizationOptions",
     " PERIODIC=4"},
    {"catalog.cpmd.LANCZOS_RESET", "lanczosDiagonalizationOptions",
     " RESET=3"},
    {"catalog.cpmd.LANCZOS_PARAMETERS", "lanczosParametersCount",
     " LANCZOS PARAMETERS N=2\n"},
    {"catalog.cpmd.LANCZOS_PARAMETER", "lanczosParametersCount",
     " LANCZOS PARAMETERS N=2\n"},
    {"catalog.cpmd.LANCZOS_PARAMETERS_PAYLOAD", "lanczosParametersPayload",
     "4 16 2 1e-08"},
    {"catalog.cpmd.DAVIDSON_DIAGONALIZATION", "davidsonDiagonalization",
     " DAVIDSON DIAGONALIZATION\n"},
    {"catalog.cpmd.DAVIDSON_PARAMETERS", "davidsonParameters",
     " DAVIDSON PARAMETERS\n"},
    {"catalog.cpmd.DAVIDSON_PARAMETER", "davidsonParameters",
     " DAVIDSON PARAMETERS\n"},
    {"catalog.cpmd.ALEXANDER_MIXING", "alexanderMixing",
     " ALEXANDER MIXING\n"},
    {"catalog.cpmd.ANDERSON_MIXING_GSPACE", "andersonMixingGspace",
     " G-SPACE"},
    {"catalog.cpmd.ANDERSON_MIXING", "andersonMixingCount",
     " ANDERSON MIXING "},
    {"catalog.cpmd.ANDERSON_MIXING_PAYLOAD", "andersonMixingPayload",
     "0.2 0.1"},
    {"catalog.cpmd.BROYDEN_MIXING", "broydenMixingOptions",
     " BROYDEN MIXING "},
    {"catalog.cpmd.BROYDEN_MIXING_ADAPT", "broydenMixingOptions", " ADAPT"},
    {"catalog.cpmd.BROYDEN_MIXING_MIX", "broydenMixingPayload", "MIX="},
    {"catalog.cpmd.BROYDEN_MIXING_CUTBROY", "broydenMixingPayload",
     "CUTBROY="},
    {"catalog.cpmd.BROYDEN_MIXING_W02", "broydenMixingPayload", "W02="},
    {"catalog.cpmd.BROYDEN_MIXING_NFRBROY", "broydenMixingPayload",
     "NFRBROY="},
    {"catalog.cpmd.BROYDEN_MIXING_RESET", "broydenMixingPayload", "RESET="},
    {"catalog.cpmd.BROYDEN_MIXING_KERMIX", "broydenMixingPayload",
     "KERMIX="},
    {"catalog.cpmd.BROYDEN_MIXING_PAYLOAD", "broydenMixingPayload",
     "MIX=0.3"},
    {"catalog.cpmd.DIIS_MIXING", "diisMixingCount", " DIIS MIXING N=2\n"},
    {"catalog.cpmd.DIIS_MIXING_PAYLOAD", "diisMixingPayload", "0.1 4"},
    {"catalog.cpmd.MOVERHO", "moverhoMixing", " MOVERHO\n"},
    {"catalog.cpmd.EXTRAPOLATE_WFN", "extrapolateWfnOptions",
     " EXTRAPOLATE WFN "},
    {"catalog.cpmd.EXTRAPOLATE_WFN_STORE", "extrapolateWfnOptions",
     " STORE"},
    {"catalog.cpmd.EXTRAPOLATE_WFN_ASPC", "extrapolateWfnOptions", " ASPC"},
    {"catalog.cpmd.EXTRAPOLATE_WFN_CSTEPS", "extrapolateWfnOptions",
     " CSTEPS=3"},
    {"catalog.cpmd.EXTRAPOLATE_WFN_ORDER", "extrapolateWfnOrder", "5"},
    {"catalog.cpmd.EXTRAPOLATE_CONSTRAINT", "extrapolateConstraintOrder",
     " EXTRAPOLATE CONSTRAINT\n"},
    {"catalog.cpmd.TSDE", "tsdeOptions", " TSDE "},
    {"catalog.cpmd.TSDE_NOPREC", "tsdeOptions", " NOPREC"},
    {"catalog.cpmd.TSDP", "tsdpOptions", " TSDP "},
    {"catalog.cpmd.TSDP_LINE", "tsdpOptions", " LINE"},
    {"catalog.cpmd.TCGP", "tcgp", " TCGP\n"},
    {"catalog.cpmd.TSDC", "tsdc", " TSDC\n"},
    {"catalog.cpmd.STEEPEST_DESCENT", "steepestDescentOptions",
     " STEEPEST DESCENT "},
    {"catalog.cpmd.STEEPEST_DESCENT_ELECTRONS", "steepestDescentOptions",
     " ELECTRONS"},
    {"catalog.cpmd.STEEPEST_DESCENT_NOPREC", "steepestDescentOptions",
     " NOPREC"},
    {"catalog.cpmd.STEEPEST_DESCENT_IONS", "steepestDescentOptions",
     " IONS"},
    {"catalog.cpmd.STEEPEST_DESCENT_LINE", "steepestDescentOptions",
     " LINE"},
    {"catalog.cpmd.STEEPEST_DESCENT_CELL", "steepestDescentOptions",
     " CELL"},
    {"catalog.cpmd.CONJUGATE_GRADIENT", "conjugateGradientOptions",
     " CONJUGATE GRADIENT "},
    {"catalog.cpmd.CONJUGATE_GRADIENTS", "conjugateGradientOptions",
     " CONJUGATE GRADIENT "},
    {"catalog.cpmd.CONJUGATE_GRADIENT_ELECTRONS",
     "conjugateGradientOptions", " ELECTRONS"},
    {"catalog.cpmd.CONJUGATE_GRADIENT_NOPREC", "conjugateGradientOptions",
     " NOPREC"},
    {"catalog.cpmd.CONJUGATE_GRADIENT_MINIMIZE", "conjugateGradientOptions",
     " MINIMIZE"},
    {"catalog.cpmd.CONJUGATE_GRADIENT_IONS", "conjugateGradientOptions",
     " IONS"},
    {"catalog.cpmd.ODIIS_OPTIONS", "odiisOptions", " ODIIS "},
    {"catalog.cpmd.ODIIS_NOPREC", "odiisOptions", " NOPREC"},
    {"catalog.cpmd.ODIIS_NO_RESET", "odiisOptions", " NO_RESET=6"},
    {"catalog.cpmd.ODIIS_VECTORS", "odiisVectors", "7"},
    {"catalog.cpmd.HAMILTONIAN_CUTOFF", "hamiltonianCutoff",
     " HAMILTONIAN CUTOFF\n"},
    {"catalog.cpmd.GDIIS", "gdiisVectors", " GDIIS\n"},
    {"catalog.cpmd.LBFGS", "lbfgsOptions", " LBFGS "},
    {"catalog.cpmd.LBFGS_NREM", "lbfgsOptions", " NREM"},
    {"catalog.cpmd.LBFGS_PAYLOAD", "lbfgsPayload", "5"},
    {"catalog.cpmd.LBFGS_NTRUST", "lbfgsNtrust", " LBFGS NTRUST\n"},
    {"catalog.cpmd.LBFGS_NRESTT", "lbfgsNrestt", " LBFGS NRESTT\n"},
    {"catalog.cpmd.LBFGS_NTRSTR", "lbfgsNtrstr", " LBFGS NTRSTR\n"},
    {"catalog.cpmd.LBFGS_TRUSTR", "lbfgsTrustr", " LBFGS TRUSTR\n"},
    {"catalog.cpmd.PRFO", "prfoOptions", " PRFO "},
    {"catalog.cpmd.PRFO_NVAR", "prfoOptions", " NVAR"},
    {"catalog.cpmd.PRFO_PAYLOAD", "prfoPayload", "9"},
    {"catalog.cpmd.PRFO_MODE", "prfoMode", " PRFO MODE\n"},
    {"catalog.cpmd.PRFO_MDLOCK", "prfoMdlock", " PRFO MDLOCK\n"},
    {"catalog.cpmd.PRFO_TOLENV", "prfoTolenv", " PRFO TOLENV\n"},
    {"catalog.cpmd.PRFO_TRUSTP", "prfoTrustp", " PRFO TRUSTP\n"},
    {"catalog.cpmd.PRFO_OMIN", "prfoOmin", " PRFO OMIN\n"},
    {"catalog.cpmd.PRFO_NSVIB", "prfoNsvib", " PRFO NSVIB\n"},
    {"catalog.cpmd.PRFO_CORE", "prfoCoreAtoms", " PRFO CORE=3\n"},
    {"catalog.cpmd.PRFO_NSMAXP", "prfoNsmaxp", " PRFO NSMAXP\n"},
    {"catalog.cpmd.PRFO_PRJHES", "prfoProjectedHessian",
     " PRFO PRJHES\n"},
    {"catalog.cpmd.PRFO_DISPL", "prfoDisplacement", " PRFO DISPL\n"},
    {"catalog.cpmd.PRFO_HESSTYPE", "prfoHessianType", " PRFO HESSTYPE\n"},
    {"catalog.cpmd.HESSCORE", "hesscore", " HESSCORE\n"},
    {"catalog.cpmd.BFGS", "bfgs", " BFGS\n"},
    {"catalog.cpmd.RFO", "rfoOrder", " RFO ORDER=3\n"},
    {"catalog.cpmd.RFO_ORDER", "rfoOrder", " RFO ORDER=3\n"},
    {"catalog.cpmd.INR_PARAMETER", "inrParametersCount",
     " INR PARAMETERS N=2\n"},
    {"catalog.cpmd.INR_PARAMETERS", "inrParametersCount",
     " INR PARAMETERS N=2\n"},
    {"catalog.cpmd.TURBOCICCIO", "implicitNewtonOptions",
     " IMPLICIT NEWTON "},
    {"catalog.cpmd.IMPLICIT_NEWTON_CONTINUE", "implicitNewtonOptions",
     " CONTINUE"},
    {"catalog.cpmd.IMPLICIT_NEWTON_PRECONDITIONED", "implicitNewtonOptions",
     " PRECONDITIONED"},
    {"catalog.cpmd.IMPLICIT_NEWTON_ALTERNATIVE", "implicitNewtonOptions",
     " ALTERNATIVE"},
    {"catalog.cpmd.IMPLICIT_NEWTON_STEP", "implicitNewtonOptions", " STEP"},
    {"catalog.cpmd.IMPLICIT_NEWTON_VERBOSE", "implicitNewtonOptions",
     " VERBOSE"},
    {"catalog.cpmd.TURBOCICCIO_PARAMETER", "inrParametersCount",
     " INR PARAMETERS N=2\n"},
    {"catalog.cpmd.TURBOCICCIO_PARAMETERS", "inrParametersCount",
     " INR PARAMETERS N=2\n"},
    {"catalog.cpmd.INR_PARAMETERS_PAYLOAD", "inrParametersPayload",
     "0.1 1e-04"},
    {"catalog.cpmd.IMPLICIT_NEWTON", "implicitNewtonOptions",
     " IMPLICIT NEWTON "},
    {"catalog.cpmd.IMPLICIT_NEWTON_MAXITER", "implicitNewtonMaxIter", "12"},
    {"catalog.cpmd.MIXSD", "mixsd", " MIXSD\n"},
    {"catalog.cpmd.MIXDIIS", "mixdiis", " MIXDIIS\n"},
    {"catalog.cpmd.RESTART_OPTIONS", "restartOptions", " RESTART "},
    {"catalog.cpmd.RESTART_WAVEFUNCTION_OPTION", "restartOptions",
     " WAVEFUNCTION"},
    {"catalog.cpmd.RESTART_COORDINATES", "restartOptions", " COORDINATES"},
    {"catalog.cpmd.RESTART_ALL", "restartOptions", " ALL"},
    {"catalog.cpmd.INTFILE", "intFileOptions", " INTFILE "},
    {"catalog.cpmd.INTFILE_READ", "intFileOptions", " READ"},
    {"catalog.cpmd.INTFILE_WRITE", "intFileOptions", " WRITE"},
    {"catalog.cpmd.INTFILE_FILENAME", "intFileOptions", " FILENAME"},
    {"catalog.cpmd.INTFILE_NAME", "intFileName", "interface.dat"},
    {"catalog.cpmd.INITIALIZE_WAVEFUNCTION",
     "initializeWavefunctionOptions", " INITIALIZE WAVEFUNCTION "},
    {"catalog.cpmd.INITIALIZE_WAVEFUNCTION_ATOMIC",
     "initializeWavefunctionOptions", " ATOMIC"},
    {"catalog.cpmd.INITIALIZE_WAVEFUNCTION_PRIMITIVE",
     "initializeWavefunctionOptions", " PRIMITIVE"},
    {"catalog.cpmd.RATTLE_PARAMETERS", "rattleParameters", "30 1e-06"},
    {"catalog.cpmd.ORTHOGONALIZATION", "orthogonalizationOptions",
     " ORTHOGONALIZATION "},
    {"catalog.cpmd.ORTHOGONALIZATION_LOWDIN", "orthogonalizationOptions",
     " LOWDIN"},
    {"catalog.cpmd.ORTHOGONALIZATION_MATRIX", "orthogonalizationOptions",
     " MATRIX"},
    {"catalog.cpmd.QUENCH_OPTIONS", "quenchOptions", " QUENCH "},
    {"catalog.cpmd.QUENCH_IONS", "quenchOptions", " IONS"},
    {"catalog.cpmd.QUENCH_ELECTRONS", "quenchOptions", " ELECTRONS"},
    {"catalog.cpmd.QUENCH_BO", "quenchOptions", " BO"},
    {"catalog.cpmd.QUENCH_CELL", "quenchOptions", " CELL"},
    {"catalog.cpmd.RANDOMIZE", "randomizeOptions", " RANDOMIZE "},
    {"catalog.cpmd.RANDOMIZE_DENSITY", "randomizeOptions", " DENSITY"},
    {"catalog.cpmd.RANDOMIZE_AMPLITUDE", "randomizeAmplitude", "0.02"},
    {"catalog.cpmd.USE_MTS", "useMts", " USE_MTS\n"},
    {"catalog.cpmd.NABDY_ZMAX", "nabdyZmax", " NABDY_ZMAX\n"},
    {"catalog.cpmd.NABDY_SOFT", "nabdySoft", " NABDY_SOFT\n"},
    {"catalog.cpmd.NABDY_REDISTR_AMPLI", "nabdyRedistributeAmplitude",
     " NABDY_REDISTR_AMPLI\n"},
    {"catalog.cpmd.NABDY_SCALEP", "nabdyScaleP", " NABDY_SCALEP\n"},
    {"catalog.cpmd.NABDY_THERMO", "nabdyThermo", " NABDY_THERMO\n"},
    {"catalog.cpmd.WANNIER_PARAMETER", "wannierParameters",
     " WANNIER PARAMETER\n"},
    {"catalog.cpmd.WANNIER_OPTIMIZATION", "wannierOptimization",
     " WANNIER OPTIMIZATION "},
    {"catalog.cpmd.WANNIER_OPTIMIZATION_JACOBI", "wannierOptimization",
     " JACOBI"},
    {"catalog.cpmd.WANNIER_NPROC", "wannierNproc", " WANNIER NPROC\n"},
    {"catalog.cpmd.WANNIER_RELOCALIZE_IN_SCF", "wannierRelocalizeInScf",
     " WANNIER RELOCALIZE_IN_SCF\n"},
    {"catalog.cpmd.WANNIER_RECOMPUTE_DIPOLE_MATRICES_EVERY",
     "wannierRecomputeDipoleMatricesEvery",
     " WANNIER RECOMPUTE_DIPOLE_MATRICES_EVERY\n"},
    {"catalog.cpmd.WANNIER_RELOCALIZE_EVERY", "wannierRelocalizeEvery",
     " WANNIER RELOCALIZE_EVERY\n"},
    {"catalog.cpmd.WANNIER_TYPE", "wannierType", " WANNIER TYPE "},
    {"catalog.cpmd.WANNIER_TYPE_RESTA", "wannierType", " RESTA"},
    {"catalog.cpmd.WANNIER_REFERENCE", "wannierReference",
     " WANNIER REFERENCE\n"},
    {"catalog.cpmd.WANNIER_SERIAL", "wannierSerial", " WANNIER SERIAL\n"},
    {"catalog.cpmd.WANNIER_DOS", "wannierDos", " WANNIER DOS\n"},
    {"catalog.cpmd.WANNIER_MOLECULAR", "wannierMolecular",
     " WANNIER MOLECULAR\n"},
    {"catalog.cpmd.WANNIER_WFNOUT", "wannierWfnOutOptions",
     " WANNIER WFNOUT "},
    {"catalog.cpmd.WANNIER_WFNOUT_OPTIONS", "wannierWfnOutOptions",
     " WANNIER WFNOUT "},
    {"catalog.cpmd.WANNIER_WFNOUT_PARTIAL", "wannierWfnOutOptions",
     " PARTIAL"},
    {"catalog.cpmd.WANNIER_WFNOUT_DENSITY", "wannierWfnOutOptions",
     " DENSITY"},
    {"catalog.cpmd.WANNIER_WFNOUT_PAYLOAD", "wannierWfnOutPayload", "1 3"},
    {"catalog.cpmd.PARA_USE_MPI_IN_PLACE", "paraUseMpiInPlace",
     " PARA_USE_MPI_IN_PLACE\n"},
    {"catalog.cpmd.PARA_BUFF_SIZE", "paraBuffSize", " PARA_BUFF_SIZE\n"},
    {"catalog.cpmd.PARA_STACK_BUFF_SIZE", "paraStackBuffSize",
     " PARA_STACK_BUFF_SIZE\n"},
    {"catalog.cpmd.CP_GROUPS", "cpGroups", " CP_GROUPS\n"},
    {"catalog.cpmd.FILE_FUSION", "fileFusionPayload", " FILE FUSION\n"},
    {"catalog.cpmd.FILE_MERGE", "fileMergePayload", " FILE MERGE\n"},
    {"catalog.cpmd.FILE_SEPARATION", "fileSeparationPayload",
     " FILE SEPARATION\n"},
    {"catalog.cpmd.NO_RESET", "noReset", " NO_RESET\n"},
    {"catalog.cpmd.USE_IN_STREAM", "useInStream", " USE_IN_STREAM\n"},
    {"catalog.cpmd.USE_OUT_STREAM", "useOutStream", " USE_OUT_STREAM\n"},
    {"catalog.cpmd.USE_CUBLAS", "useCublas", " USE_CUBLAS\n"},
    {"catalog.cpmd.USE_CUFFT", "useCufft", " USE_CUFFT\n"},
    {"catalog.cpmd.BLAS_N_STREAMS_PER_DEVICE", "blasNStreamsPerDevice",
     " BLAS_N_STREAMS_PER_DEVICE\n"},
    {"catalog.cpmd.BLAS_N_DEVICES_PER_TASK", "blasNDevicesPerTask",
     " BLAS_N_DEVICES_PER_TASK\n"},
    {"catalog.cpmd.FFT_N_STREAMS_PER_DEVICE", "fftNStreamsPerDevice",
     " FFT_N_STREAMS_PER_DEVICE\n"},
    {"catalog.cpmd.FFT_N_DEVICES_PER_TASK", "fftNDevicesPerTask",
     " FFT_N_DEVICES_PER_TASK\n"},
    {"catalog.cpmd.USE_MPI_IO", "useMpiIo", " USE_MPI_IO\n"},
    {"catalog.cpmd.TRACE", "traceOptions", " TRACE "},
    {"catalog.cpmd.TRACE_ALL", "traceOptions", " TRACE ALL"},
    {"catalog.cpmd.TRACE_MASTER", "traceOptions", " TRACE ALL MASTER"},
    {"catalog.cpmd.TRACE_PROCEDURE", "traceProcedure",
     " TRACE_PROCEDURE\n"},
    {"catalog.cpmd.TRACE_MAX_DEPTH", "traceMaxDepth",
     " TRACE_MAX_DEPTH\n"},
    {"catalog.cpmd.TRACE_MAX_CALLS", "traceMaxCalls",
     " TRACE_MAX_CALLS\n"},
    {"catalog.cpmd.PROPERTIES", "properties", " PROPERTIES\n"},
    {"catalog.cpmd.VDW_CORRECTION", "vdwCorrection", " VDW CORRECTION"},
    {"catalog.cpmd.VDW_CORRECTION_ON", "vdwCorrection", " ON"},
    {"catalog.cpmd.VDW_WANNIER", "vdwWannier", " VDW WANNIER"},
    {"catalog.cpmd.VDW_WANNIER_OFF", "vdwWannier", " OFF"},
    {"catalog.cpmd.DCACP", "dcacp", " DCACP\n"},
    {"catalog.cpmd.ISOLATED_MOLECULE", "isolatedMolecule",
     " ISOLATED MOLECULE\n"},
    {"catalog.cpmd.MAXRUNTIME", "maxRuntime", " MAXRUNTIME\n"},
    {"catalog.cpmd.TIMESTEP_ELECTRONS", "timestepElectrons",
     " TIMESTEP ELECTRONS\n"},
    {"catalog.cpmd.TIMESTEP_IONS", "timestepIons", " TIMESTEP IONS\n"},
    {"catalog.cpmd.CMASS", "cellMass", " CMASS\n"},
    {"catalog.cpmd.TEMPERATURE_ELECTRON", "temperatureElectron",
     " TEMPERATURE ELECTRON\n"},
    {"catalog.cpmd.TEMPERATURE", "temperature", " TEMPERATURE RAMP\n"},
    {"catalog.cpmd.TEMPERATURE_RAMP", "temperatureRamp",
     " TEMPERATURE RAMP\n"},
    {"catalog.cpmd.TEMPERATURE_RAMP_TIME", "temperatureRampTime",
     "300 400 25"},
    {"catalog.cpmd.TEMPERATURE_RAMP_RATE", "temperatureRampRate",
     "300 400 25"},
    {"catalog.cpmd.RESCALE_VELOCITIES", "rescaleOldVelocities",
     " RESCALE OLD VELOCITIES\n"},
    {"catalog.cpmd.RESCALE_OLD_VELOCITIES", "rescaleOldVelocities",
     " RESCALE OLD VELOCITIES\n"},
    {"catalog.cpmd.REVERSE_VELOCITIES", "reverseVelocities",
     " REVERSE VELOCITIES\n"},
    {"catalog.cpmd.SUBTRACT_COMVEL", "subtractComVelocity",
     " SUBTRACT COMVEL\n"},
    {"catalog.cpmd.SUBTRACT_ROTVEL", "subtractRotVelocity",
     " SUBTRACT ROTVEL\n"},
    {"catalog.cpmd.SUBTRACT", "subtractComVelocity", " SUBTRACT COMVEL\n"},
    {"catalog.cpmd.COMVEL", "subtractComVelocity", " SUBTRACT COMVEL\n"},
    {"catalog.cpmd.ROTVEL", "subtractRotVelocity", " SUBTRACT ROTVEL\n"},
    {"catalog.cpmd.PRNGSEED", "prngSeed", " PRNGSEED\n"},
    {"catalog.cpmd.TEMPCONTROL_IONS", "tempControlIons",
     " TEMPCONTROL IONS\n"},
    {"catalog.cpmd.TEMPCONTROL_ELECTRONS", "tempControlElectrons",
     " TEMPCONTROL ELECTRONS\n"},
    {"catalog.cpmd.TEMPCONTROL_CELL", "tempControlCell",
     " TEMPCONTROL CELL\n"},
    {"catalog.cpmd.TEMPCONTROL", "tempControlIons",
     " TEMPCONTROL IONS\n"},
    {"catalog.cpmd.BERENDSEN_IONS", "berendsenIons",
     " BERENDSEN IONS\n"},
    {"catalog.cpmd.BERENDSEN_ELECTRONS", "berendsenElectrons",
     " BERENDSEN ELECTRONS\n"},
    {"catalog.cpmd.BERENDSEN_CELL", "berendsenCell",
     " BERENDSEN CELL\n"},
    {"catalog.cpmd.CONVERGENCE_CELL", "convergenceCell",
     " CONVERGENCE CELL\n"},
    {"catalog.cpmd.CONVERGENCE_ADAPT", "convergenceAdapt",
     " CONVERGENCE ADAPT\n"},
    {"catalog.cpmd.CONVERGENCE_ENERGY", "convergenceEnergy",
     " CONVERGENCE ENERGY\n"},
    {"catalog.cpmd.CONVERGENCE_CALFOR", "convergenceCalfor",
     " CONVERGENCE CALFOR\n"},
    {"catalog.cpmd.CONVERGENCE_RELAX", "convergenceRelax",
     " CONVERGENCE RELAX\n"},
    {"catalog.cpmd.CONVERGENCE_RHOFIX", "convergenceRhofix",
     " CONVERGENCE RHOFIX\n"},
    {"catalog.cpmd.CONVERGENCE_INITIAL", "convergenceInitial",
     " CONVERGENCE INITIAL\n"},
    {"catalog.cpmd.CONVERGENCE_CONSTRAINT", "convergenceConstraint",
     " CONVERGENCE CONSTRAINT\n"},
    {"catalog.cpmd.NOSE_IONS_PAYLOAD", "noseIonsThermostat",
     "300 1200 250"},
    {"catalog.cpmd.NOSE_IONS_LOCAL", "noseIonsLocalThermostatCount",
     " NOSE IONS LOCAL"},
    {"catalog.cpmd.NOSE_IONS_LOCAL_T0", "noseIonsLocalT0",
     " NOSE IONS LOCAL T0"},
    {"catalog.cpmd.NOSE_IONS_LOCAL_THERMOSTATS",
     "noseIonsLocalThermostats", "301 1201 251"},
    {"catalog.cpmd.NOSE_IONS_LOCAL_RANGES", "noseIonsLocalRangeCount",
     "  2\n  1 1 4"},
    {"catalog.cpmd.NOSE_IONS_LOCAL_RANGES", "noseIonsLocalRanges", "1 1 4"},
    {"catalog.cpmd.NOSE_IONS_CAFES", "noseIonsCafesGroupCount",
     " NOSE IONS CAFES"},
    {"catalog.cpmd.NOSE_IONS_CAFES_GROUPS", "noseIonsCafesGroups",
     "1 4 300 1200"},
    {"catalog.cpmd.NOSE_ELECTRONS_PAYLOAD", "noseElectronsThermostat",
     "0.5 900"},
    {"catalog.cpmd.NOSE_CELL", "noseCellThermostat", " NOSE CELL\n"},
    {"catalog.cpmd.NOSE_CELL_PAYLOAD", "noseCellThermostat", "1.5 800"},
    {"catalog.cpmd.NOSE_PARAMETER", "noseParameters", " NOSE PARAMETERS\n"},
    {"catalog.cpmd.NOSE_PARAMETERS", "noseParameters", "3 4 5 6.0 7 8"},
    {"catalog.cpmd.ANNEALING_IONS", "annealingIons",
     " ANNEALING IONS\n"},
    {"catalog.cpmd.ANNEALING_ELECTRONS", "annealingElectrons",
     " ANNEALING ELECTRONS\n"},
    {"catalog.cpmd.ANNEALING_CELL", "annealingCell",
     " ANNEALING CELL\n"},
    {"catalog.cpmd.DAMPING", "damping", " DAMPING\n"},
    {"catalog.cpmd.DAMPING_IONS", "dampingIons", " DAMPING IONS\n"},
    {"catalog.cpmd.DAMPING_ELECTRONS", "dampingElectrons",
     " DAMPING ELECTRONS\n"},
    {"catalog.cpmd.DAMPING_CELL", "dampingCell", " DAMPING CELL\n"},
    {"catalog.cpmd.HESSIAN", "hessian", " HESSIAN SCHLEGEL PARTIAL\n"},
    {"catalog.cpmd.PROJECT", "project", " PROJECT FULL\n"},
    {"catalog.cpmd.STRESS_TENSOR", "stressTensorSample",
     " STRESS TENSOR VIRIAL\n"},
    {"catalog.cpmd.STRESS_TENSOR_SAMPLE", "stressTensorSample",
     " STRESS TENSOR VIRIAL\n"},
    {"catalog.cpmd.STRESS_TENSOR_VIRIAL", "stressTensorVirial",
     " STRESS TENSOR VIRIAL\n"},
    {"catalog.cpmd.CLASSTRESS", "classStressSample", " CLASSTRESS\n"},
    {"catalog.cpmd.STORE_SELECTION", "storeSelection",
     " STORE WAVEFUNCTION DENSITY"},
    {"catalog.cpmd.STORE_SELECTION_WAVEFUNCTION", "storeSelection",
     " WAVEFUNCTION"},
    {"catalog.cpmd.STORE_SELECTION_DENSITY", "storeSelection", " DENSITY"},
    {"catalog.cpmd.STORE_INTERVAL", "storeInterval", "25 SC=5"},
    {"catalog.cpmd.STORE_SC_INTERVAL", "storeSelfConsistentInterval",
     "25 SC=5"},
    {"catalog.cpmd.STORE_OFF", "storeOffSelection", " STORE OFF POTENTIAL\n"},
    {"catalog.cpmd.STORE_OFF_POTENTIAL", "storeOffSelection", " POTENTIAL"},
    {"catalog.cpmd.RESTFILE", "restFileCount", " RESTFILE SAMPLE\n"},
    {"catalog.cpmd.RESTFILE_SAMPLE", "restFileSample", "10 20 30"},
    {"catalog.cpmd.TRAJECTORY_OPTIONS", "trajectoryOptions",
     " TRAJECTORY XYZ BINARY FORCES RANGE SAMPLE\n"},
    {"catalog.cpmd.TRAJECTORY_XYZ", "trajectoryOptions", " XYZ"},
    {"catalog.cpmd.TRAJECTORY_BINARY", "trajectoryOptions", " BINARY"},
    {"catalog.cpmd.TRAJECTORY_FORCES", "trajectoryOptions", " FORCES"},
    {"catalog.cpmd.TRAJECTORY_RANGE_OPTION", "trajectoryOptions", " RANGE"},
    {"catalog.cpmd.TRAJECTORY_SAMPLE_OPTION", "trajectoryOptions", " SAMPLE"},
    {"catalog.cpmd.TRAJECTORY_SAMPLE", "trajectorySample", "\n  7\n"},
    {"catalog.cpmd.TRAJECTORY_RANGE", "trajectoryRange", "1 4"},
    {"catalog.cpmd.MOVIE_SAMPLE", "movieSample", " MOVIE SAMPLE\n"},
    {"catalog.cpmd.MOVIE_OFF", "movieOff", " MOVIE OFF\n"},
    {"catalog.cpmd.MOVIE", "movieSample", " MOVIE SAMPLE\n"},
    {"catalog.cpmd.ENERGYBANDS", "energyBands", " ENERGYBANDS\n"},
    {"catalog.cpmd.EXTERNAL_POTENTIAL", "externalPotential",
     " EXTERNAL POTENTIAL ADD\n"},
    {"catalog.cpmd.EXTERNAL_POTENTIAL_ADD", "externalPotentialAdd",
     " EXTERNAL POTENTIAL ADD\n"},
    {"catalog.cpmd.ELECTROSTATIC_POTENTIAL", "electrostaticPotential",
     " ELECTROSTATIC POTENTIAL SAMPLE=4\n"},
    {"catalog.cpmd.ELECTROSTATIC_POTENTIAL_SAMPLE",
     "electrostaticPotentialSample", "SAMPLE=4"},
    {"catalog.cpmd.DIPOLE_DYNAMICS", "dipoleDynamics",
     " DIPOLE DYNAMICS\n"},
    {"catalog.cpmd.DIPOLE_DYNAMICS_SAMPLE", "dipoleDynamicsSample",
     " DIPOLE DYNAMICS SAMPLE WANNIER\n"},
    {"catalog.cpmd.DIPOLE_DYNAMICS_WANNIER", "dipoleDynamicsWannier",
     " DIPOLE DYNAMICS SAMPLE WANNIER\n"},
    {"catalog.cpmd.RHOOUT", "rhoOut", " RHOOUT BANDS SAMPLE=5\n"},
    {"catalog.cpmd.RHOOUT_SAMPLE", "rhoOutSample", "SAMPLE=5"},
    {"catalog.cpmd.RHOOUT_BANDS_COUNT", "rhoOutBandsCount",
     " RHOOUT BANDS SAMPLE=5\n"},
    {"catalog.cpmd.RHOOUT_BANDS", "rhoOutBands", "1 3"},
    {"catalog.cpmd.ELF", "elf", " ELF PARAMETER\n"},
    {"catalog.cpmd.ELF_PARAMETERS", "elfParameters", "0.8 0.01"},
    {"catalog.cpmd.COMPRESS", "compress", " COMPRESS WRITE32\n"},
    {"catalog.cpmd.COMPRESS_WRITE32", "compress", " WRITE32"},
    {"catalog.cpmd.MEMORY", "memory", " MEMORY CHECK SMALL\n"},
    {"catalog.cpmd.MEMORY_CHECK", "memory", " CHECK"},
    {"catalog.cpmd.MEMORY_SMALL", "memory", " SMALL"},
    {"catalog.cpmd.CHECK_MEMORY", "checkMemory", " CHECK MEMORY\n"},
    {"catalog.cpmd.REAL_SPACE_WFN", "realSpaceWfn", " REAL SPACE WFN\n"},
    {"catalog.cpmd.REALSPACE_WFN", "realSpaceWfn", " REAL SPACE WFN\n"},
    {"catalog.cpmd.REAL_SPACE_WFN_KEEP", "realSpaceWfnKeep",
     " REAL SPACE WFN KEEP SIZE\n"},
    {"catalog.cpmd.REAL_SPACE_WFN_SIZE", "realSpaceWfnSize", "2048"},
    {"catalog.cpmd.SPLINE", "splineOptions",
     " SPLINE POINTS QFUNCTION INIT RANGE\n"},
    {"catalog.cpmd.SPLINE_OPTIONS", "splineOptions",
     " SPLINE POINTS QFUNCTION INIT RANGE\n"},
    {"catalog.cpmd.SPLINE_POINTS_OPTION", "splineOptions", " POINTS"},
    {"catalog.cpmd.SPLINE_QFUNCTION", "splineOptions", " QFUNCTION"},
    {"catalog.cpmd.SPLINE_INIT", "splineOptions", " INIT"},
    {"catalog.cpmd.SPLINE_RANGE_OPTION", "splineOptions", " RANGE"},
    {"catalog.cpmd.SPLINE_POINTS", "splinePoints", "\n  64\n"},
    {"catalog.cpmd.SPLINE_RANGE", "splineRange", "\n  8\n"},
    {"catalog.cpmd.FINITE_DIFFERENCE", "finiteDifferences",
     " FINITE DIFFERENCES\n"},
    {"catalog.cpmd.FINITE_DIFFERENCES", "finiteDifferences",
     " FINITE DIFFERENCES\n"},
    {"catalog.cpmd.FINITE_DIFFERENCES_COORD", "finiteDifferences", " COORD="},
    {"catalog.cpmd.FINITE_DIFFERENCES_RADIUS", "finiteDifferences",
     " RADIUS="},
    {"catalog.cpmd.TASKGROUPS", "taskGroups", " TASKGROUPS CARTESIAN MINI\n"},
    {"catalog.cpmd.TASKGROUPS_CARTESIAN", "taskGroups",
     " TASKGROUPS CARTESIAN"},
    {"catalog.cpmd.TASKGROUPS_COUNT", "taskGroupsCount",
     " TASKGROUPS CARTESIAN MINI\n"},
    {"catalog.cpmd.TASKGROUPS_MINI", "taskGroups",
     " TASKGROUPS CARTESIAN MINI\n"},
    {"catalog.cpmd.DISTRIBUTE_FNL", "distributeFnl",
     " DISTRIBUTE FNL ON\n"},
    {"catalog.cpmd.DISTRIBUTE_FNL_ON", "distributeFnl", " ON"},
    {"catalog.cpmd.FILEPATH", "filePath", " FILEPATH\n  restart/path"},
    {"catalog.cpmd.BENCHMARK", "benchmark", " BENCHMARK\n"},
    {"catalog.cpmd.MIRROR", "mirror", " MIRROR\n"},
    {"catalog.cpmd.SHIFT_POTENTIAL", "shiftPotential",
     " SHIFT POTENTIAL\n"},
    {"catalog.cpmd.GLOC_WFNOUT_PAYLOAD", "glocWfnOutPayload", "2 5"},
    {"catalog.cpmd.LSD", "lsd", " TDDFT\n LSD\n SSIC"},
};

static const struct CatalogCoverage dft_scalar_coverage[] = {
    {"catalog.dft.USE_CP", "directives", " USE_CP\n"},
    {"catalog.dft.USE_LIBXC", "directives", " USE_LIBXC\n"},
    {"catalog.dft.LSD", "lsd", " LSD\n"},
    {"catalog.dft.GC_CUTOFF", "gcCutoff", " GC-CUTOFF\n"},
    {"catalog.dft.LIBRARY", "directives", " LIBRARY CP LIBXC\n"},
    {"catalog.dft.KERNEL_LIBRARY", "directives",
     " KERNEL_LIBRARY LIBXC CP\n"},
    {"catalog.dft.MTS_LOW_FUNC_LIBRARY", "directives",
     " MTS_LOW_FUNC_LIBRARY CP LIBXC\n"},
    {"catalog.dft.SCALES", "directives", " SCALES 0.8 0.2\n"},
    {"catalog.dft.KERNEL_SCALES", "directives",
     " KERNEL_SCALES 0.7 0.3\n"},
    {"catalog.dft.MTS_LOW_FUNC_SCALES", "directives",
     " MTS_LOW_FUNC_SCALES 0.6 0.4\n"},
    {"catalog.dft.COMPATIBILITY", "directives", " COMPATIBILITY\n"},
    {"catalog.dft.ANALYTICAL_DIV", "directives", " ANALYTICAL_DIV\n"},
    {"catalog.dft.NUMERICAL_DIV", "directives", " NUMERICAL_DIV\n"},
    {"catalog.dft.PBE_FLEX_KAPPA", "directives", " PBE_FLEX_KAPPA\n"},
    {"catalog.dft.PBE_FLEX_MU", "directives", " PBE_FLEX_MU\n"},
    {"catalog.dft.PBE_FLEX_BETA", "directives", " PBE_FLEX_BETA\n"},
    {"catalog.dft.PBE_FLEX_GAMMA", "directives", " PBE_FLEX_GAMMA\n"},
    {"catalog.dft.PBE_FLEX_UEG_CORRELATION", "directives",
     " PBE_FLEX_UEG_CORRELATION PZ\n"},
    {"catalog.dft.GRADIENT_CORRECTION", "directives",
     " GRADIENT CORRECTION EXCH CORREL BECKE88 LYP\n"},
    {"catalog.dft.HARTREE_FOCK", "directives", " HARTREE-FOCK\n"},
    {"catalog.dft.HARTREE", "directives", " HARTREE\n"},
    {"catalog.dft.SLATER", "directives", " SLATER\n"},
    {"catalog.dft.LDA_CORRELATION", "directives", " LDA CORRELATION PZ\n"},
    {"catalog.dft.OLDCODE", "oldCode", " OLDCODE\n"},
    {"catalog.dft.NEWCODE", "newCode", " NEWCODE\n"},
    {"catalog.dft.XC_DRIVER", "xcDriver", " XC_DRIVER\n"},
    {"catalog.dft.LIBXC", "libxc", " LIBXC\n"},
    {"catalog.dft.LR_KERNEL", "lrKernel", " LR KERNEL\n"},
    {"catalog.dft.REFUNCT", "refunct", " REFUNCT\n"},
    {"catalog.dft.MTS_HIGH_FUNC", "mtsHighFunc", " MTS_HIGH_FUNC\n"},
    {"catalog.dft.MTS_LOW_FUNC", "mtsLowFunc", " MTS_LOW_FUNC\n"},
    {"catalog.dft.HFX", "hfx", " HFX\n"},
    {"catalog.dft.HFX_BLOCK_SIZE", "directives", " HFX_BLOCK_SIZE\n"},
    {"catalog.dft.SCALED_EXCHANGE", "directives", " SCALED EXCHANGE\n"},
    {"catalog.dft.HFX_DISTRIBUTION", "directives",
     " HFX_DISTRIBUTION BLOCK_CYCLIC\n"},
    {"catalog.dft.RANGE_SEPARATION", "directives", " RANGE SEPARATION\n"},
    {"catalog.dft.SCREENED_EXCHANGE", "directives",
     " SCREENED EXCHANGE ERFC\n"},
    {"catalog.dft.BECKE_BETA", "directives", " BECKE BETA\n"},
    {"catalog.dft.EXCHANGE_TABLE", "directives", " EXCHANGE TABLE NO\n"},
    {"catalog.dft.HFX_SCALE", "directives", " HFX_SCALE 0.35\n"},
    {"catalog.dft.KERNEL_HFX_SCALE", "directives",
     " KERNEL_HFX_SCALE 0.45\n"},
    {"catalog.dft.MTS_LOW_FUNC_HFX_SCALE", "directives",
     " MTS_LOW_FUNC_HFX_SCALE 0.55\n"},
    {"catalog.dft.PHFX", "directives", " PHFX\n"},
    {"catalog.dft.PXGC", "directives", " PXGC\n"},
    {"catalog.dft.PCGC", "directives", " PCGC\n"},
    {"catalog.dft.PXLDA", "directives", " PXLDA\n"},
    {"catalog.dft.PCLDA", "directives", " PCLDA\n"},
    {"catalog.dft.HFX_SCREENING", "hfxScreening", " HFX-SCREENING\n"},
    {"catalog.dft.ACM0", "directives", " ACM0\n"},
    {"catalog.dft.ACM1", "directives", " ACM1\n"},
    {"catalog.dft.ACM3", "directives", " ACM3\n"},
    {"catalog.dft.FORCE_NEW_HFX", "directives", " FORCE_NEW_HFX\n"},
    {"catalog.dft.SMOOTHING", "directives", " SMOOTHING\n"},
    {"catalog.dft.HUBBARD", "hubbard", " HUBBARD\n"},
    {"catalog.dft.CORRELATION", "correlation", " CORRELATION\n"},
    {"catalog.dft.EXCHANGE", "exchange", " EXCHANGE\n"},
    {"catalog.dft.BECKE88", "becke88", " BECKE88\n"},
    {"catalog.dft.ALPHA", "alpha", " ALPHA\n"},
    {"catalog.dft.BETA", "beta", " BETA\n"},
};

static const struct CatalogCoverage *find_coverage(
    const struct CatalogCoverage *coverage, size_t ncoverage,
    const char *feature_id) {
  for (size_t i = 0; i < ncoverage; ++i) {
    if (strcmp(coverage[i].feature_id, feature_id) == 0)
      return &coverage[i];
  }
  return NULL;
}

static int decks_have_token(char **decks, int ndecks, const char *token) {
  for (int i = 0; i < ndecks; ++i) {
    if (strstr(decks[i], token))
      return 1;
  }
  return 0;
}

static int coverage_entry_is_valid(const struct CatalogCoverage *entry,
                                   char **decks, int ndecks) {
  const CPMDCFeatureEntry *feature = cpmdc_feature_find(entry->feature_id);
  if (!feature) {
    fprintf(stderr, "missing catalog feature [%s]\n", entry->feature_id);
    return 0;
  }
  if (feature->kind != CPMDC_FEATURE_KEYWORD) {
    fprintf(stderr, "catalog feature [%s] is not keyword kind\n",
            entry->feature_id);
    return 0;
  }
  if (!decks_have_token(decks, ndecks, entry->render_token)) {
    fprintf(stderr, "catalog feature [%s] mapped to field [%s] lacks rendered token [%s]\n",
            entry->feature_id, entry->field_name, entry->render_token);
    return 0;
  }
  return 1;
}

static int catalog_keyword_is_covered(const char *feature_id) {
  if (find_coverage(cpmd_coverage,
                    sizeof(cpmd_coverage) / sizeof(cpmd_coverage[0]),
                    feature_id))
    return 1;
  if (find_coverage(dft_scalar_coverage,
                    sizeof(dft_scalar_coverage) /
                        sizeof(dft_scalar_coverage[0]),
                    feature_id))
    return 1;
  if (strcmp(feature_id, "catalog.dft.FUNCTIONAL") == 0 ||
      starts_with(feature_id, "catalog.dft.FUNCTIONAL_"))
    return 1;
  return 0;
}

static int check_catalog_coverage(char **decks, int ndecks) {
  for (size_t i = 0; i < sizeof(cpmd_coverage) / sizeof(cpmd_coverage[0]);
       ++i) {
    if (!coverage_entry_is_valid(&cpmd_coverage[i], decks, ndecks))
      return -1;
  }
  for (size_t i = 0;
       i < sizeof(dft_scalar_coverage) / sizeof(dft_scalar_coverage[0]); ++i) {
    if (!coverage_entry_is_valid(&dft_scalar_coverage[i], decks, ndecks))
      return -1;
  }
  if (!decks_have_token(decks, ndecks, " FUNCTIONAL ")) {
    fprintf(stderr, "catalog.dft.FUNCTIONAL lacks rendered token\n");
    return -1;
  }
  const CPMDCFeatureEntry *features = cpmdc_feature_table();
  size_t nfeatures = cpmdc_feature_count();
  for (size_t i = 0; i < nfeatures; ++i) {
    const char *id = features[i].feature_id;
    if (features[i].kind != CPMDC_FEATURE_KEYWORD)
      continue;
    if (!starts_with(id, "catalog.cpmd.") && !starts_with(id, "catalog.dft."))
      continue;
    if (!catalog_keyword_is_covered(id)) {
      fprintf(stderr, "catalog keyword [%s] has no typed coverage mapping\n",
              id);
      return -1;
    }
  }
  return 0;
}

static const char *k_fixture_files[] = {
    "params_cp_md.bin",
    "params_dft_functionals.bin",
    "params_cpmd_geometry.bin",
    "params_dft_scalars.bin",
    "params_cpmd_dynamics.bin",
    "params_cpmd_misc.bin",
    "params_long_tail_sections.bin",
    "params_vdw_controls.bin",
    "params_system_controls.bin",
    "params_system_kpoints_monkhorst.bin",
    "params_system_kpoints_bands.bin",
    "params_system_cdft_acceptor_wmult.bin",
    "params_system_couplings_prod.bin",
    "params_system_couplings_linres.bin",
    "params_system_couplings_lists.bin",
    "params_system_cell_qualifiers.bin",
    "params_system_cell_vectors.bin",
    "params_system_bad_occupation.bin",
    "params_atoms_extras.bin",
    "params_system_multiplicity_section.bin",
    "params_system_multiplicity_top.bin",
    "params_system_has_charge_zero.bin",
};

/* Paths live in main. A heap copy here is a LeakSanitizer failure at exit. */
static int fixture_path(const char *dir, const char *name, char *path,
                        size_t cap) {
  int n = snprintf(path, cap, "%s/%s", dir, name);
  if (n < 0 || (size_t)n >= cap) {
    fprintf(stderr, "fixture path truncated for %s/%s\n", dir, name);
    return -1;
  }
  return 0;
}

int main(int argc, char **argv) {
  if (argc != 2) {
    fprintf(stderr, "usage: %s FIXTURE_DIR\n", argv[0]);
    return 2;
  }
  enum { NFIXTURES = sizeof(k_fixture_files) / sizeof(k_fixture_files[0]) };
  enum { k_fixture_cap = 4096 };
  char storage[NFIXTURES + 1][k_fixture_cap];
  char *fixture[NFIXTURES + 1] = {0};
  for (int i = 0; i < NFIXTURES; ++i) {
    if (fixture_path(argv[1], k_fixture_files[i], storage[i + 1],
                     k_fixture_cap) != 0)
      return 1;
    fixture[i + 1] = storage[i + 1];
  }
  /* inventory must resolve CP and DFT catalog ids */
  if (!cpmdc_feature_find("catalog.section.PIMD") ||
      !cpmdc_feature_find("catalog.section.VDW") ||
      !cpmdc_feature_find("catalog.cpmd.EMASS") ||
      !cpmdc_feature_find("catalog.dft.FUNCTIONAL_BLYP") ||
      !cpmdc_feature_find("catalog.dft.FUNCTIONAL_PBE0")) {
    fprintf(stderr, "inventory find failed for CP/DFT catalog ids\n");
    return 1;
  }
  const char *cp_need[] = {
      "&CPMD", "MOLECULAR DYNAMICS", "EMASS", "400.0", "NOSE IONS",
      "ANNEALING IONS", "TIMESTEP", "RESTART WAVEFUNCTION", "TRAJECTORY",
      "&SYSTEM", "SCALE S=0.5", "CHARGE", "1", "&DFT", "FUNCTIONAL BLYP",
  };
  const char *dft_need[] = {
      "&DFT", "FUNCTIONAL PBE0", "LSD", "GC-CUTOFF", "&PIMD", "TROTTER",
      "&VDW", "VDW CORRECTION",
  };
  const char *geometry_need[] = {
      "&CPMD", "OPTIMIZE GEOMETRY CLASSICAL XYZ SAMPLE", "3",
      "OPTIMIZE COMBINED XYZ SAMPLE", "4", "CONVERGENCE ORBITALS", "2e-06",
      "CONVERGENCE GEOMETRY", "0.0001", "MAXSTEP", "50", "MAXITER", "12",
      "TIMESTEP", "3", "EMASS", "450", "&SYSTEM", "CUTOFF", "80", "&DFT",
      "FUNCTIONAL PBE",
  };
  const char *dft_scalars_need[] = {
      "&DFT", "FUNCTIONAL PBE0", "LSD", "GC-CUTOFF", "1e-08",
      "XC_DRIVER", "LIBXC", "GGA_X_PBE GGA_C_PBE", "LR KERNEL", "REFUNCT",
      "MTS_HIGH_FUNC", "PBE0", "MTS_LOW_FUNC", "PBE", "HFX",
      "HFX-SCREENING", "0.2", "HUBBARD", "U 1 4.0", "ALPHA", "0.25",
      "BETA", "0.75", "OLDCODE", "NEWCODE", "CORRELATION", "LYP",
      "EXCHANGE", "B88", "BECKE88",
  };
  const char *cpmd_dynamics_need[] = {
      "&CPMD", "MOLECULAR DYNAMICS", "MOLECULAR DYNAMICS CP",
      "MOLECULAR DYNAMICS BO", "MOLECULAR DYNAMICS EH",
      "MOLECULAR DYNAMICS PT", "MOLECULAR DYNAMICS CLASSICAL",
      "MOLECULAR DYNAMICS FILE", "TRAJECTORY.in",
      "MOLECULAR DYNAMICS FILE XYZ NSKIP=2 NSAMPLE=5",
      "MOLECULAR DYNAMICS BD", "4",
      "PARRINELLO-RAHMAN NPT SHOCK TOLKINC=0.01", "CHEBY", "CAYLEY",
      "RUNGE-KUTTA", "FORCEMATCH", "MAXRUNTIME", "3600",
      "TIMESTEP ELECTRONS", "2.5", "TIMESTEP IONS", "5", "CMASS", "1500",
      "CONVERGENCE CELL", "0.0002", "CONVERGENCE ADAPT", "0.0003",
      "CONVERGENCE ENERGY", "0.0004", "CONVERGENCE CALFOR", "0.0005",
      "CONVERGENCE RELAX", "12", "CONVERGENCE RHOFIX", "0.0006",
      "CONVERGENCE INITIAL", "0.0007", "CONVERGENCE CONSTRAINT",
      "0.01 0.02",
      "TEMPERATURE ELECTRON", "0.125", "TEMPERATURE RAMP", "300 400 25",
      "RESCALE OLD VELOCITIES", "REVERSE VELOCITIES", "SUBTRACT COMVEL",
      "20", "SUBTRACT ROTVEL", "40", "PRNGSEED", "12345",
      "TEMPCONTROL IONS", "300 0.01", "TEMPCONTROL ELECTRONS",
      "0.5 0.001", "TEMPCONTROL CELL", "1.5 0.02", "BERENDSEN IONS",
      "300 100", "BERENDSEN ELECTRONS", "0.5 50", "BERENDSEN CELL",
      "1.5 75", "NOSE", "NOSE IONS ULTRA MASSIVE CENTROIDOFF T0",
      "300 1200 250", "NOSE IONS LOCAL T0", "2", "301 1201 251",
      "302 1202 252", "2", "1 1 4", "2 5 8", "NOSE IONS CAFES",
      "2", "1 4 300 1200", "5 8 302 1202", "NOSE ELECTRONS",
      "0.5 900", "NOSE CELL", "1.5 800", "NOSE PARAMETERS",
      "3 4 5 6.0 7 8", "BERENDSEN", "LANGEVIN", "ANNEALING",
      "ANNEALING IONS", "0.98", "ANNEALING ELECTRONS", "0.97",
      "ANNEALING CELL", "0.96", "IONS 300 50", "DAMPING", "0.21 0.22 0.23",
      "DAMPING IONS", "0.11",
      "DAMPING ELECTRONS", "0.12", "DAMPING CELL", "0.13",
      "DIPOLE DYNAMICS",
      "REAL SPACE WFN",
      "HESSIAN SCHLEGEL PARTIAL", "PROJECT FULL", "STRESS TENSOR VIRIAL",
      "15", "CLASSTRESS", "20", "QUENCH", "RATTLE", "SHAKE",
      "CONSTRAINT", "FIX COM", "TROTTER", "8", "RESTART",
  };
  const char *cpmd_misc_need[] = {
      "&CPMD", "PRINT", "FORCES ON", "STORE", "WAVEFUNCTION",
      "STRUCTURE BONDS ANGLES DIHEDRALS SELECT", "1 2 3",
      "STORE WAVEFUNCTION DENSITY", "25 SC=5", "STORE OFF POTENTIAL",
      "RESTFILE SAMPLE", "3", "10 20 30",
      "TRAJECTORY XYZ BINARY FORCES RANGE SAMPLE", "1 4", "7",
      "MOVIE SAMPLE", "9", "MOVIE OFF",
      "ENERGYBANDS", "EXTERNAL POTENTIAL ADD",
      "ELECTROSTATIC POTENTIAL SAMPLE=4", "DIPOLE DYNAMICS SAMPLE WANNIER",
      "6", "RHOOUT BANDS SAMPLE=5", "2", "1 3", "ELF PARAMETER",
      "0.8 0.01",
      "WANNIER PARAMETER", "0.1 1e-06 0.5 200",
      "WANNIER OPTIMIZATION JACOBI", "WANNIER NPROC", "4",
      "WANNIER RELOCALIZE_IN_SCF", "WANNIER RECOMPUTE_DIPOLE_MATRICES_EVERY",
      "6", "WANNIER RELOCALIZE_EVERY", "7", "WANNIER TYPE RESTA",
      "WANNIER REFERENCE", "0.1 0.2 0.3", "WANNIER SERIAL",
      "WANNIER DOS", "WANNIER MOLECULAR", "WANNIER WFNOUT PARTIAL DENSITY",
      "1 3", "PARA_USE_MPI_IN_PLACE", "PARA_BUFF_SIZE", "1024",
      "PARA_STACK_BUFF_SIZE", "2048",
      "COMPRESS WRITE32", "MEMORY CHECK SMALL", "CHECK MEMORY",
      "REAL SPACE WFN KEEP SIZE", "2048", "SPLINE POINTS QFUNCTION INIT RANGE", "64", "FINITE DIFFERENCES",
      "0.01 COORD=1 2 3 RADIUS=4", "TASKGROUPS CARTESIAN MINI", "2",
      "DISTRIBUTE FNL ON", "CP_GROUPS", "1 2 3", "FILE FUSION",
      "left.restart", "right.restart", "FILE MERGE", "merge-a.restart",
      "merge-b.restart", "10 20 1", "0.1 0.2 0.3", "FILE SEPARATION",
      "split-a.restart", "split-b.restart", "NO_RESET", "11",
      "FILEPATH", "restart/path", "BENCHMARK",
      "1 2 3 4 5 6 7 8 9 10", "MIRROR", "SHIFT POTENTIAL", "0.25",
      "GLOCALIZATION PARAMETERS", "0.2 1e-05 0.01 150 -1",
      "GLOCALIZATION OPTIMIZATION SD INTEGRATION",
      "GFUNCTIONAL TYPE ZETANUMBER", "SPREAD RSPACE=0.7 0.2",
      "PIPPO LAGRANGE=1e-08 40", "STEP TUNING", "G_ANTISYM PENALTY",
      "G_KICK", "G_COMPLEX", "G_REAL", "READ MATRIX", "G_STEP TUNE",
      "GLOC WFNOUT REAL PARTIAL", "2 5",
      "NO_GEO_CHECK", "BROKEN", "DISTRIBUTED LINALG ON",
      "LINALG NEWORTHO OFF", "DISORTHO_BSIZE", "32", "BLOCKSIZE STATES",
      "64", "ALLTOALL SINGLE", "GSHELL", "LOCAL POTENTIAL",
      "CENTER MOLECULE OFF", "CENTER MOLECULE ON", "DIIS", "ODIIS", "PCG",
      "DIAGONALIZATION", "FREE-ENERGY", "INTERFACE", "QMMM",
      "BICANONICAL ENSEMBLE",
      "CDFT ALL NEWTON HDA PROJECT AUTO NOCCOR RESWF PHIOUT",
      "1.0 2.0 0.3 0.4 50", "3.0 4.0", "VGFACTOR", "0.2 0.1",
      "VMIRROR", "COMBINE SYSTEMS REFLECT SAB NONORTH",
      "1 2 3 4 4 0.25", "5 6", "KSHAM MATRIX ROUT", "7 8",
      "CZONES SET", "0.1 0.2 0.3", "0.4 0.5", "WOUT SLICE",
      "0.25 10", "XFMQC", "11", "PROPERTIES",
      "DEBUG CODE MEMORY FILEOPEN FORCES NOACC HUBBARD",
      "KOHN-SHAM ENERGIES NOWAVEFUNCTION", "6",
      "SURFACE HOPPING NEW RESTART SHIFT=0.25",
      "ROKS TRIPLET LOCALIZED EXPERT",
      "1 2 3 4 5 6 7 8 9 10 11 12", "PATH SAMPLING",
      "FIXRHO UPWFN PCG", "FIXRHO VECT", "5", "FIXRHO LOOP", "2 9",
      "FIXRHO WFTOL", "1e-05", "BOGOLIUBOV CORRECTION OFF",
      "VIBRATIONAL ANALYSIS LR IN ACLIMAX GAUSS SAMPLE MODE=3", "9",
      "ELECTRONIC SPECTRA", "SPIN-ORBIT COUPLING", "2 4",
      "PROPAGATION SPECTRA", "PROPAGATION DISTRUB", "GAUGEPULSE",
      "GAUGEFIELD", "0.75", "NACV", "ORBITAL HARDNESS LR",
      "PATH INTEGRAL", "PATH MINIMIZATION",
      "LANGEVIN CPMD OPTIMAL SMART CUSTOM MOVECM CENTROIDOFF", "0.02",
      "QMMMEASY", "INTERFACE GMX IPHIGENIE ESP PCGFIRST",
      "TROTTER FACTOR=2", "0.1 0.2",
      "0.3 0.4", "TROTTER FACTORIZATION", "0.75",
      "TROTTER FACTORIZATION OFF", "LINEAR RESPONSE",
      "HARMONIC REFERENCE OFF",
      "SCALED MASSES OFF", "TDDFT", "LSD", "SSIC", "0.5",
      "NONORTHOGONAL ORBITALS ON", "1e-06",
      "LANCZOS DIAGONALIZATION ALL NEW PERIODIC=4",
      "LANCZOS PARAMETERS N=2", "4 16 2 1e-08", "0.5 2e-08",
      "DAVIDSON DIAGONALIZATION", "DAVIDSON PARAMETERS", "8 1e-06 4",
      "ALEXANDER MIXING", "0.15", "ANDERSON MIXING G-SPACE N=2",
      "0.2 0.1", "0.5 0.05", "BROYDEN MIXING ADAPT",
      "MIX=0.3 CUTBROY=5 W02=0.01 NFRBROY=4 RESET=8 KERMIX=0.7",
      "DIIS MIXING N=2", "0.1 4", "0.4 8", "MOVERHO", "0.25",
      "EXTRAPOLATE WFN STORE ASPC CSTEPS=3", "5",
      "EXTRAPOLATE CONSTRAINT", "2",
      "TSDE NOPREC", "TSDP LINE", "TCGP", "TSDC",
      "STEEPEST DESCENT ELECTRONS NOPREC IONS LINE CELL",
      "CONJUGATE GRADIENT ELECTRONS NOPREC MINIMIZE IONS",
      "ODIIS NOPREC NO_RESET=6", "7", "HAMILTONIAN CUTOFF", "0.001",
      "GDIIS", "8",
      "LBFGS NREM", "5", "LBFGS NTRUST", "6", "LBFGS NRESTT", "2",
      "LBFGS NTRSTR", "3", "LBFGS TRUSTR", "0.4", "PRFO NVAR", "9",
      "PRFO MODE", "2", "PRFO MDLOCK", "1", "PRFO TOLENV", "0.0001",
      "PRFO TRUSTP", "0.25", "PRFO OMIN", "0.02", "PRFO NSVIB",
      "PRFO CORE=3", "1 2 4", "PRFO NSMAXP", "7", "PRFO PRJHES",
      "PRFO DISPL", "0.015", "PRFO HESSTYPE", "HESSCORE", "BFGS",
      "RFO ORDER=3", "INR PARAMETERS N=2", "0.1 1e-04", "0.2 2e-04",
      "IMPLICIT NEWTON CONTINUE PRECONDITIONED ALTERNATIVE STEP VERBOSE",
      "12", "MIXSD", "0.4", "MIXDIIS", "0.5",
      "RESTART WAVEFUNCTION COORDINATES ALL",
      "INTFILE READ WRITE FILENAME", "interface.dat",
      "INITIALIZE WAVEFUNCTION ATOMIC PRIMITIVE", "RATTLE", "30 1e-06",
      "ORTHOGONALIZATION LOWDIN MATRIX", "QUENCH IONS ELECTRONS BO CELL",
      "RANDOMIZE DENSITY", "0.02", "USE_MTS", "NABDY_ZMAX", "6",
      "NABDY_SOFT", "0.1", "NABDY_REDISTR_AMPLI", "NABDY_SCALEP",
      "NABDY_THERMO", "300 0.1", "USE_IN_STREAM", "USE_OUT_STREAM",
      "USE_CUBLAS", "USE_CUFFT", "BLAS_N_STREAMS_PER_DEVICE", "3",
      "BLAS_N_DEVICES_PER_TASK", "2", "FFT_N_STREAMS_PER_DEVICE", "4",
      "FFT_N_DEVICES_PER_TASK", "1", "USE_MPI_IO", "TRACE ALL",
      "TRACE_PROCEDURE", "cp_wavefunction", "TRACE_MAX_DEPTH", "5",
      "TRACE_MAX_CALLS", "50",
  };
  const char *vdw_controls_need[] = {
      "&CPMD",
      "VDW CORRECTION ON",
      "VDW WANNIER OFF",
      "DCACP",
      "&VDW",
      "EMPIRICAL CORRECTION",
      "VDW PARAMETERS",
      "ALL DFT-D2",
      "S6GRIMME",
      "PBE",
      "CUTOFF",
      "0.01",
      "CELL",
      "1 1 0",
      "DFT-D3 PARAMETERS THREEBODY NUMGRAD",
      "94.868329 40.0",
      "DFT-D3 FUNCTIONAL VERSION=4 TZ",
      "PBE0",
      "DFT-D3 NO_CONTRIBUTION",
      "1 2",
      "END EMPIRICAL CORRECTION",
      "CUSTOM VDW NOTE",
      "kept",
  };
  const char *system_controls_need[] = {
      "&SYSTEM", "SYMMETRY", "0", "ANGSTROM", "CELL", "14 1 1 0 0 0",
      "REFERENCE CELL", "15 1 1 0 0 0", "CLASSICAL CELL",
      "16 1.1 1.2 0 0 0", "ISOTROPIC CELL", "ZFLEXIBLE CELL", "CUTOFF",
      "CHECK SYMMETRY", "2e-05", "90", "NOSPHERICAL CUTOFF", "HFX CUTOFF",
      "35 140", "DENSITY CUTOFF", "360", "DENSITY CUTOFF NUMBER", "64",
      "DUAL", "5", "CONSTANT CUTOFF", "0.8 0.2 75", "BOX WALLS", "6.5",
      "CHARGE", "1", "NSUP", "2", "STATES", "4", "OCCUPATION FIXED",
      "2 1 1 0", "EXTERNAL FIELD", "0.01 0.02 0.03", "WCUT 0.45",
      "WGAUSS 2", "0.1234", "0.5678", "COUPLINGS FD=0.01",
      "DONOR 2 WMULT", "1 3", "2 4", "ACCEPTOR 2 HDAS", "2 4", "1 3",
      "POINT GROUP MOLECULE DELTA=0.0001", "DNH 2",
      "LOW SPIN EXCITATION ROKS PENALTY LSETS", "0.75",
      "LSE PARAMETERS", "2 1", "MODIFIED GOEDECKER PARAMETERS",
      "-0.25 0.25", "ENERGY PROFILE",
      "POISSON SOLVER HOCKNEY PARAMETER", "1.2", "MESH", "24 24 32",
      "KPOINTS SCALED ONLYDIAG BLOCK=2 ALL NOSWAP", "0 0 0 0.5",
      "0.5 0 0 0.5",
      "SCALE CARTESIAN SX=2 SY=3 SZ=4", "DOUBLE GRID ON", "PRESSURE", "12.5",
      "STRESS TENSOR", "1 0.1 0.2 0.1 2 0.3 0.2 0.3 3",
      "SYMMETRIZE COORDINATES", "TESR", "4", "ISOLATED MOLECULE",
      "CENTER MOLECULE ON", "CENTER MOLECULE OFF", "SURFACE XY", "POLYMER",
      "CLUSTER", "SHOCK VELOCITY", "4500",
  };
  const char *system_monkhorst_need[] = {
      "&SYSTEM", "KPOINTS BLOCK=1 CALCULATED MONKHORST-PACK SYMMETRIZED FULL KDP",
      "2 3 4 SHIFT=0.5 0.25 0",
  };
  const char *system_kpoint_bands_need[] = {
      "&SYSTEM", "KPOINTS BANDS SCALED", "4 0 0 0 0.5 0.5 0",
      "0 0 0 0 0 0 0",
  };
  const char *system_cdft_acceptor_wmult_need[] = {
      "&SYSTEM", "ACCEPTOR 2 WMULT", "2 4", "5 6",
  };
  const char *system_couplings_prod_need[] = {
      "&SYSTEM", "COUPLINGS PROD=0.02",
  };
  const char *system_couplings_linres_need[] = {
      "&SYSTEM", "COUPLINGS LINRES TOL=1e-05 NVECT=8 SPECIFY THRESHOLDS BRUTE FORCE",
      "0.1 0.2", "0.3 0.4", "0.5 0.6",
  };
  const char *system_couplings_lists_need[] = {
      "&SYSTEM", "COUPLINGS NSURF=2", "1 2 0.5", "2 3 0.75",
      "COUPLINGS NAT=3", "1 4 7",
  };
  const char *system_cell_qualifiers_need[] = {
      "&SYSTEM", "CELL ABSOLUTE DEGREE", "10 11 12 90 100 110",
      "REFERENCE CELL ABSOLUTE DEGREE", "13 14 15 80 85 95",
      "CLASSICAL CELL ABSOLUTE DEGREE", "16 17 18 70 75 85",
      "CHECK SYMMETRY OFF", "-1",
  };
  const char *system_cell_vectors_need[] = {
      "&SYSTEM", "CELL VECTORS", "1 0 0 0 2 0 0 0 3",
      "REFERENCE CELL VECTORS", "2 0 0 0 3 0 0 0 4",
  };
  const char *long_tail_sections_need[] = {
      "&ATOM", "ATOM SYMBOL", "H", "&BASIS", "BASIS SET", "DZVP",
      "&CLAS", "CLASSICAL FORCEFIELD", "demo.ff", "&EAM", "EAM POTENTIAL",
      "Cu.eam", "&EXTE", "EXTERNAL FIELD", "1.0", "&HARDNESS",
      "CHEMICAL HARDNESS", "1.25", "&INFO", "PRINT LEVEL", "LOW",
      "&LINRES", "DAVIDSON PARAMETER", "12", "&MOLSTATES", "STATE FILE",
      "states.dat", "&MTS", "MTS FACTOR", "4", "&NLCC", "NLCC ON",
      "&PATH", "REACTION COORDINATE", "path.dat", "&PIMD",
      "TROTTER FACTOR", "16", "&POTENTIAL", "POTENTIAL FILE", "bias.dat",
      "&PROP", "DIPOLE MOMENT", "&PTDDFT", "PROP_TSTEP", "0.25", "&RESP",
      "RESP CHARGES", "ON", "&TDDFT", "LR-TDDFT", "SINGLET", "&VDW",
      "VDW PARAMETERS", "GRIMME", "&VECTORS", "VECTOR FILE", "wf.vec",
      "&WAVEFUNCTION", "WAVEFUNCTION FILE", "RESTART.1",
  };
  if (check_deck(fixture[1], cp_need, (int)(sizeof(cp_need) / sizeof(cp_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[2], dft_need, (int)(sizeof(dft_need) / sizeof(dft_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[3], geometry_need,
                 (int)(sizeof(geometry_need) / sizeof(geometry_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[4], dft_scalars_need,
                 (int)(sizeof(dft_scalars_need) /
                       sizeof(dft_scalars_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[5], cpmd_dynamics_need,
                 (int)(sizeof(cpmd_dynamics_need) /
                       sizeof(cpmd_dynamics_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[6], cpmd_misc_need,
                 (int)(sizeof(cpmd_misc_need) /
                       sizeof(cpmd_misc_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[7], long_tail_sections_need,
                 (int)(sizeof(long_tail_sections_need) /
                       sizeof(long_tail_sections_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[8], vdw_controls_need,
                 (int)(sizeof(vdw_controls_need) /
                       sizeof(vdw_controls_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[9], system_controls_need,
                 (int)(sizeof(system_controls_need) /
                       sizeof(system_controls_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[10], system_monkhorst_need,
                 (int)(sizeof(system_monkhorst_need) /
                       sizeof(system_monkhorst_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[11], system_kpoint_bands_need,
                 (int)(sizeof(system_kpoint_bands_need) /
                       sizeof(system_kpoint_bands_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[12], system_cdft_acceptor_wmult_need,
                 (int)(sizeof(system_cdft_acceptor_wmult_need) /
                       sizeof(system_cdft_acceptor_wmult_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[13], system_couplings_prod_need,
                 (int)(sizeof(system_couplings_prod_need) /
                       sizeof(system_couplings_prod_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[14], system_couplings_linres_need,
                 (int)(sizeof(system_couplings_linres_need) /
                       sizeof(system_couplings_linres_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[15], system_couplings_lists_need,
                 (int)(sizeof(system_couplings_lists_need) /
                       sizeof(system_couplings_lists_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[16], system_cell_qualifiers_need,
                 (int)(sizeof(system_cell_qualifiers_need) /
                       sizeof(system_cell_qualifiers_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[17], system_cell_vectors_need,
                 (int)(sizeof(system_cell_vectors_need) /
                       sizeof(system_cell_vectors_need[0]))) != 0)
    return 1;
  const char *atoms_extras_need[] = {
      "CONSTRAINTS", "END CONSTRAINTS", "DIST", "GROWTH",
      "ISOTOPE", "VELOCITIES", "END VELOCITIES", "DUMMY ATOMS", "TYPE4",
      "CHANGE BONDS", "GENERATE COORDINATES",
      "LOC=S", "SKIP=P", "KLEINMAN-BYLANDER", "RAGGIO", "NLCC",
      "HUBBARD NUATM=", "4.500000",
      "HFX SCREENING", "HFX_BLOCK_SIZE", "HFX_DISTRIBUTION", "BLOCK-CYCLIC",
      " VDW CORRECTION\n",
      "&VDW", "EMPIRICAL CORRECTION", "ALL DFT-D3",
      "DFT-D3 FUNCTIONAL VERSION=3\n   pbe\n", "S6GRIMME\n   TPSS\n",
      "VDW-CUTOFF", "VDW-CELL", "END EMPIRICAL CORRECTION",
      "1 2 1.800000 GROWTH 0.050000",
      "18.000000",
      "1 0.100000 0.200000 0.300000",
      "TYPE4 1 2 0.500000 0.500000",
      "2 2 2",
      "&PROP", "DIPOLE MOMENT", "LOCALIZE", "CUBECENTER",
      "0.000000 0.000000 1.000000", "CUBEFILE ORBITALS", "5 6",
      "&LINRES", "CONVERGENCE", "MAXSTEP", "HTHRS",
      "&PIMD", "TROTTER DIMENSION", "FACMASS", "CENTROID DYNAMICS",
      "&PATH", "REPLICA NUMBER", "NLOOP",
      "&TDDFT", "STATES", "TAMM-DANCOFF", "DIAGONALIZER DAVIDSON",
      "&RESP", "WEIGHT", "HYPERBOLIC",
      "&EXTE", "EFIELD", "0.000000 0.000000 0.001000",
      "&VECTORS", "NEWORTHO", "OVERLAP",
  };
  if (check_deck(fixture[19], atoms_extras_need,
                 (int)(sizeof(atoms_extras_need) /
                       sizeof(atoms_extras_need[0]))) != 0)
    return 1;
  {
    /* Typed vdwParams omits RADIUS (unrecognized by OpenCPMD empvdwin). */
    char vdw_deck[CPMDC_BLOCKS];
    if (render_deck_file(fixture[19], vdw_deck, sizeof(vdw_deck)) != 0)
      return 1;
    const char *vdw_sec = strstr(vdw_deck, "&VDW");
    if (!vdw_sec || strstr(vdw_sec, "RADIUS") != NULL) {
      fprintf(stderr, "unexpected RADIUS in &VDW section:\n%s\n", vdw_deck);
      return 1;
    }
  }
  {
    /* Programmatic &VDW rendering: D2, D3(BJ), invalid grimme/s6,
     * auto-enabling VDW CORRECTION / VDW WANNIER, and respecting explicit
     * &CPMD VDW / DCACP settings. */
    const struct {
      const char *functional;
      const char *grimme;
      double s6;
      const char *want1;
      const char *want2;
      const char *forbid;
      int expect_fail;
      const char *reason_sub;
    } vdw_cases[] = {
        {"BLYP", "D2", 0.0, " VDW CORRECTION\n", "  ALL DFT-D2\n",
         "DFT-D3 FUNCTIONAL", 0, NULL},
        {"BLYP", "D3(BJ)", 0.0, "  ALL DFT-D3\n",
         "  DFT-D3 FUNCTIONAL VERSION=4\n   b-lyp\n", "S6GRIMME", 0, NULL},
        {"PBE", "D9", 0.0, NULL, NULL, NULL, 1, "vdwParams.grimme"},
        {"PBE", "D2", 0.99, NULL, NULL, NULL, 1, "S6GRIMME"},
    };
    for (size_t ci = 0; ci < sizeof(vdw_cases) / sizeof(vdw_cases[0]); ++ci) {
      struct capn arena;
      capn_init_malloc(&arena);
      capn_ptr root = capn_root(&arena);
      struct CPMDVdwSection vdw;
      memset(&vdw, 0, sizeof(vdw));
      vdw.empiricalCorrection = 1;
      vdw.grimme = (capn_text){(int)strlen(vdw_cases[ci].grimme),
                               vdw_cases[ci].grimme, root.seg};
      vdw.s6 = vdw_cases[ci].s6;
      CPMDVdwSection_ptr vdw_ptr = new_CPMDVdwSection(root.seg);
      write_CPMDVdwSection(&vdw, vdw_ptr);
      CPMDInputSection_list secs = new_CPMDInputSection_list(root.seg, 1);
      struct CPMDInputSection sec;
      memset(&sec, 0, sizeof(sec));
      sec.which = CPMDInputSection_vdwParams;
      sec.vdwParams = vdw_ptr;
      set_CPMDInputSection(&sec, secs, 0);
      struct CPMDParams params;
      memset(&params, 0, sizeof(params));
      params.functional = (capn_text){(int)strlen(vdw_cases[ci].functional),
                                      vdw_cases[ci].functional, root.seg};
      params.cutOffRy = 70.0;
      params.inputSections = secs;
      CPMDParams_ptr p_ptr = new_CPMDParams(root.seg);
      write_CPMDParams(&params, p_ptr);
      char deck[CPMDC_BLOCKS];
      int rc = cpmdc_params_render_input_deck(p_ptr, deck, sizeof(deck));
      if (vdw_cases[ci].expect_fail) {
        if (rc == 0 ||
            !strstr(cpmdc_params_render_reason(), vdw_cases[ci].reason_sub)) {
          fprintf(stderr, "vdw case %zu: expected failure (%s), got rc=%d (%s)\n",
                  ci, vdw_cases[ci].reason_sub, rc, cpmdc_params_render_reason());
          capn_free(&arena);
          return 1;
        }
      } else {
        if (rc != 0 || !strstr(deck, vdw_cases[ci].want1) ||
            !strstr(deck, vdw_cases[ci].want2) ||
            (vdw_cases[ci].forbid && strstr(deck, vdw_cases[ci].forbid))) {
          fprintf(stderr, "vdw case %zu: unexpected render rc=%d:\n%s\n", ci, rc,
                  deck);
          capn_free(&arena);
          return 1;
        }
      }
      capn_free(&arena);
    }

    /* Subsection WANNIER CORRECTION auto-enables VDW WANNIER in &CPMD. */
    {
      struct capn arena;
      capn_init_malloc(&arena);
      capn_ptr root = capn_root(&arena);
      struct CPMDDirectiveSection sub;
      memset(&sub, 0, sizeof(sub));
      const char *sub_name = "WANNIER CORRECTION";
      sub.name = (capn_text){(int)strlen(sub_name), sub_name, root.seg};
      CPMDDirectiveSection_list subs = new_CPMDDirectiveSection_list(root.seg, 1);
      set_CPMDDirectiveSection(&sub, subs, 0);
      struct CPMDDirectiveSection vdw;
      memset(&vdw, 0, sizeof(vdw));
      vdw.subsections = subs;
      CPMDDirectiveSection_ptr vdw_ptr = new_CPMDDirectiveSection(root.seg);
      write_CPMDDirectiveSection(&vdw, vdw_ptr);
      CPMDInputSection_list secs = new_CPMDInputSection_list(root.seg, 1);
      struct CPMDInputSection sec;
      memset(&sec, 0, sizeof(sec));
      sec.which = CPMDInputSection_vdw;
      sec.vdw = vdw_ptr;
      set_CPMDInputSection(&sec, secs, 0);
      struct CPMDParams params;
      memset(&params, 0, sizeof(params));
      params.functional = (capn_text){4, "BLYP", root.seg};
      params.cutOffRy = 70.0;
      params.inputSections = secs;
      CPMDParams_ptr p_ptr = new_CPMDParams(root.seg);
      write_CPMDParams(&params, p_ptr);
      char deck[CPMDC_BLOCKS];
      int rc = cpmdc_params_render_input_deck(p_ptr, deck, sizeof(deck));
      if (rc != 0 || !strstr(deck, " VDW WANNIER\n") ||
          strstr(deck, " VDW CORRECTION\n") != NULL) {
        fprintf(stderr, "wannier auto-enable failed rc=%d:\n%s\n", rc, deck);
        capn_free(&arena);
        return 1;
      }
      capn_free(&arena);
    }

    /* Explicit &CPMD VDW CORRECTION OFF or DCACP is never overridden. */
    for (int mode = 0; mode < 2; ++mode) {
      struct capn arena;
      capn_init_malloc(&arena);
      capn_ptr root = capn_root(&arena);
      struct CPMDCpmdSection cpmd;
      memset(&cpmd, 0, sizeof(cpmd));
      cpmd.optimizeWavefunction = 1;
      if (mode == 0)
        cpmd.vdwCorrection = (capn_text){3, "OFF", root.seg};
      else
        cpmd.dcacp = 1;
      CPMDCpmdSection_ptr cpmd_ptr = new_CPMDCpmdSection(root.seg);
      write_CPMDCpmdSection(&cpmd, cpmd_ptr);
      struct CPMDVdwSection vdw;
      memset(&vdw, 0, sizeof(vdw));
      vdw.empiricalCorrection = 1;
      vdw.grimme = (capn_text){2, "D2", root.seg};
      CPMDVdwSection_ptr vdw_ptr = new_CPMDVdwSection(root.seg);
      write_CPMDVdwSection(&vdw, vdw_ptr);
      CPMDInputSection_list secs = new_CPMDInputSection_list(root.seg, 2);
      struct CPMDInputSection s0, s1;
      memset(&s0, 0, sizeof(s0));
      memset(&s1, 0, sizeof(s1));
      s0.which = CPMDInputSection_cpmd;
      s0.cpmd = cpmd_ptr;
      s1.which = CPMDInputSection_vdwParams;
      s1.vdwParams = vdw_ptr;
      set_CPMDInputSection(&s0, secs, 0);
      set_CPMDInputSection(&s1, secs, 1);
      struct CPMDParams params;
      memset(&params, 0, sizeof(params));
      params.functional = (capn_text){4, "BLYP", root.seg};
      params.cutOffRy = 70.0;
      params.inputSections = secs;
      CPMDParams_ptr p_ptr = new_CPMDParams(root.seg);
      write_CPMDParams(&params, p_ptr);
      char deck[CPMDC_BLOCKS];
      int rc = cpmdc_params_render_input_deck(p_ptr, deck, sizeof(deck));
      const char *want = mode == 0 ? " VDW CORRECTION OFF\n" : " DCACP\n";
      if (rc != 0 || !strstr(deck, want) ||
          strstr(deck, " VDW CORRECTION\n") != NULL ||
          strstr(deck, " VDW WANNIER\n") != NULL) {
        fprintf(stderr, "explicit cpmd vdw mode %d failed rc=%d:\n%s\n", mode,
                rc, deck);
        capn_free(&arena);
        return 1;
      }
      capn_free(&arena);
    }
  }
  if (check_kb_on_star_line(fixture[19]) != 0)
    return 1;
  if (check_render_fails(fixture[18]) != 0)
    return 1;
  /* MULTIPLICITY lands in &SYSTEM, from the section or else from the
   * top-level scalar, and a spin multiplicity turns on LSD. */
  const char *system_multiplicity_need[] = {
      "&SYSTEM", " MULTIPLICITY\n  3\n", "&CPMD", " LSD\n",
  };
  if (check_deck(fixture[20], system_multiplicity_need,
                 (int)(sizeof(system_multiplicity_need) /
                       sizeof(system_multiplicity_need[0]))) != 0)
    return 1;
  if (check_deck(fixture[21], system_multiplicity_need,
                 (int)(sizeof(system_multiplicity_need) /
                       sizeof(system_multiplicity_need[0]))) != 0)
    return 1;
  {
    /* hasCharge = true with charge = 0 on &SYSTEM overrides non-zero root
     * charge to neutral across both effective_config and deck rendering. */
    char neutral_deck[CPMDC_BLOCKS];
    if (render_deck_file(fixture[22], neutral_deck, sizeof(neutral_deck)) != 0)
      return 1;
    if (!strstr(neutral_deck, "&SYSTEM") || strstr(neutral_deck, "CHARGE")) {
      fprintf(stderr, "unexpected CHARGE in explicit-zero deck:\n%s\n",
              neutral_deck);
      return 1;
    }
    size_t sz = 0;
    unsigned char *msg = slurp(fixture[22], &sz);
    if (!msg)
      return 1;
    struct capn arena;
    CPMDParams_ptr root;
    char eff_fn[64];
    double eff_cut = 0.0;
    int eff_charge = 99, eff_mult = 0;
    int rc = cpmdc_params_root(msg, sz, &arena, &root);
    if (rc == 0) {
      rc = cpmdc_params_effective_config(root, eff_fn, sizeof(eff_fn), &eff_cut,
                                         &eff_charge, &eff_mult);
      cpmdc_params_release(&arena);
    }
    free(msg);
    if (rc != 0 || eff_charge != 0) {
      fprintf(stderr, "expected effective charge 0, got rc=%d charge=%d\n", rc,
              eff_charge);
      return 1;
    }
  }
  char *decks[17] = {0};
  for (int i = 0; i < 17; ++i) {
    decks[i] = malloc(CPMDC_BLOCKS);
    if (!decks[i])
      return 1;
    if (render_deck_file(fixture[i + 1], decks[i], CPMDC_BLOCKS) != 0) {
      free(decks[i]);
      return 1;
    }
  }
  int coverage_rc = check_catalog_coverage(decks, 11);
  for (int i = 0; i < 17; ++i)
    free(decks[i]);
  if (coverage_rc != 0)
    return 1;
  printf("OK cp_md, dft_multi, cpmd_geometry, dft_scalars, cpmd_dynamics, cpmd_misc, long_tail_sections, vdw_controls, system_controls, system_monkhorst, system_kpoint_bands, system_cdft_acceptor_wmult, system_couplings_prod, system_couplings_linres, system_couplings_lists, system_cell_qualifiers, system_cell_vectors, and system_multiplicity render + inventory finds\n");
  return 0;
}
