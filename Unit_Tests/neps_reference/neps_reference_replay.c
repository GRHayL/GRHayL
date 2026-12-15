/* Independent reference replay against the PRODUCTION heavy NEPS coefficient
 * API (ghl_m1_compute_neutrino_inelastic_coefficients and the caller-owned
 * workspace variant), linked from the landed land-validation libghl.
 *
 * generate_reference.py builds the binary fixture from the pinned vendor
 * kernel and independent triangular quadrature. Code-unit normalization uses only
 * public NRPyLeakage unit constants. No production table data, production FD
 * code, or archived metrics are used on the reference side.
 *
 * The production relaxation, drag, and normalized energy-source errors must
 * stay within the replay tolerance. The other checks cover the source sign,
 * domain and transaction behavior, vacuum, disabled scattering, the momentum
 * safeguard, and equality of cached and uncached coefficients.
 *
 * The map-only adapter block at the end is labeled evidence isolating raw
 * table-interpolation error from the complete production path.
 */
#include "ghl.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_inelastic.h"
#include "ghl_m1_neutrino_inelastic_table.h" /* map-only evidence block only */
#include "neutrino_fixture_io.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef NEPS_REFERENCE_SPECIES
#define NEPS_REFERENCE_SPECIES 2
#endif

typedef struct {
  uint64_t id, klass, expected_fail;
  double eta_e, eta_eq, theta, T_MeV, n_code, J_code;
  double lambda_code, drag_code, J_eq_code, Q_code, n_eq_code;
  double lambda_dim, drag_dim, j_eq, j, eta_cur;
} neps_reference_case;

/* The generator writes 384 off-grid, 112 sign and 24 boundary cases. */
enum { neps_reference_count = 384 + 112 + 24 };

static bool read_case(FILE *input, neps_reference_case *row) {
  if(!neutrino_fixture_read_u64(input, &row->id)
     || !neutrino_fixture_read_u64(input, &row->klass)
     || !neutrino_fixture_read_u64(input, &row->expected_fail)) {
    return false;
  }
  double *const fields[]
        = { &row->eta_e,     &row->eta_eq, &row->theta,       &row->T_MeV,
            &row->n_code,    &row->J_code, &row->lambda_code, &row->drag_code,
            &row->J_eq_code, &row->Q_code, &row->n_eq_code,   &row->lambda_dim,
            &row->drag_dim,  &row->j_eq,   &row->j,           &row->eta_cur };
  for(size_t i = 0; i < sizeof fields / sizeof fields[0]; ++i) {
    if(!neutrino_fixture_read_double(input, fields[i]) || !isfinite(*fields[i])) {
      return false;
    }
  }
  return true;
}

static int cmp_double(const void *a, const void *b) {
  const double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
static int qidx(size_t n) { return (int)floor(0.95 * (double)(n - 1)); }

typedef struct {
  double *v;
  size_t n, cap;
} vec;
static void push(vec *x, double y) {
  if(x->n == x->cap) {
    const size_t cap = x->cap ? 2 * x->cap : 256;
    double *const v = realloc(x->v, cap * sizeof(double));
    if(v == NULL) {
      ghl_error(
            "NEPS reference replay could not grow an error-sample buffer to %zu "
            "entries\n",
            cap);
    }
    x->v = v;
    x->cap = cap;
  }
  x->v[x->n++] = y;
}

/* Measure the table interpolation separately from moment reconstruction. */
static void measure_heavy_table_error(
      const neps_reference_case *reference,
      vec *relaxation_errors,
      vec *drag_errors) {
  const double coordinates[]
        = { reference->eta_e, reference->eta_eq, log(reference->theta) };
  const double *const axes[] = { ghl_neps_eta_e, ghl_neps_eta_eq, ghl_neps_log_theta };
  const int sizes[]
        = { GHL_NEPS_ELECTRON_COUNT, GHL_NEPS_NUMBER_COUNT, GHL_NEPS_THETA_COUNT };
  int indices[3];
  double weights[3];
  for(int axis = 0; axis < 3; ++axis) {
    const double coordinate = coordinates[axis];
    int lower = 0;
    int upper = sizes[axis] - 1;
    if(coordinate < axes[axis][lower] || coordinate > axes[axis][upper]) {
      return;
    }
    while(upper - lower > 1) {
      const int middle = lower + (upper - lower) / 2;
      if(coordinate < axes[axis][middle]) {
        upper = middle;
      }
      else {
        lower = middle;
      }
    }
    indices[axis] = lower;
    weights[axis] = (coordinate - axes[axis][lower])
                    / (axes[axis][lower + 1] - axes[axis][lower]);
  }

  double log_relaxation = 0.0;
  double log_drag = 0.0;
  for(int electron = 0; electron < 2; ++electron) {
    for(int number = 0; number < 2; ++number) {
      for(int temperature = 0; temperature < 2; ++temperature) {
        const size_t node
              = ((size_t)(indices[0] + electron) * sizes[1] + indices[1] + number)
                      * sizes[2]
                + indices[2] + temperature;
        const double weight = (electron ? weights[0] : 1.0 - weights[0])
                              * (number ? weights[1] : 1.0 - weights[1])
                              * (temperature ? weights[2] : 1.0 - weights[2]);
        log_relaxation += weight * ghl_neps_log_rates[node][0];
        log_drag += weight * ghl_neps_log_rates[node][1];
      }
    }
  }
  if(fabs(reference->theta - 1.0) > 1.e-6 || reference->klass != 1) {
    push(relaxation_errors, fabs(exp(log_relaxation) / reference->lambda_dim - 1.0));
    push(drag_errors, fabs(exp(log_drag) / reference->drag_dim - 1.0));
  }
}

typedef struct {
  vec lambda_, drag, jeq, qsrc, qnorm, theta, eta_eq, neq;
} errs;

/* Field-wise numeric equality: memcmp per named field catches NaN-bit changes
 * without depending on unspecified struct padding bytes. */
static int same_coeff_fields(
      const ghl_m1_neutrino_inelastic_coefficients *a,
      const ghl_m1_neutrino_inelastic_coefficients *b) {
  int bad = 0;
  bad |= memcmp(&a->J_eq_number, &b->J_eq_number, sizeof(double)) != 0;
  bad |= memcmp(&a->energy_relaxation, &b->energy_relaxation, sizeof(double)) != 0;
  bad |= memcmp(&a->momentum_relaxation, &b->momentum_relaxation, sizeof(double)) != 0;
  bad |= memcmp(&a->energy_source, &b->energy_source, sizeof(double)) != 0;
  bad |= memcmp(&a->temperature_ratio, &b->temperature_ratio, sizeof(double)) != 0;
  bad |= memcmp(&a->eta_number_equilibrium, &b->eta_number_equilibrium, sizeof(double))
         != 0;
  bad |= a->momentum_bound_applied != b->momentum_bound_applied;
  return !bad;
}

static ghl_m1_neutrino_rates make_rates(const neps_reference_case *c) {
  ghl_m1_neutrino_rates r = { 0 };
  r.species = (ghl_m1_neutrino_species_t)NEPS_REFERENCE_SPECIES;
  r.lepton_weight = r.spectral.sign = r.species == ghl_m1_neutrino_nue    ? 1
                                      : r.species == ghl_m1_neutrino_anue ? -1
                                                                          : 0;
  r.n_eq = 1.0;
  r.J_eq = 4.0;
  r.mean_energy = 4.0; /* Valid frozen Kirchhoff packet. */
  r.inelastic_scattering = true;
  r.spectral.available = true;
  r.spectral.temperature_MeV = c->T_MeV;
  r.spectral.mu_e_MeV = c->eta_e * c->T_MeV;
  return r;
}

int main(int argc, char **argv) {
  if(argc != 3) {
    fprintf(stderr, "Usage: %s FIXTURE.bin REPLAY-METRICS.json\n", argv[0]);
    return 2;
  }
  const char *out_path = argv[2];
  FILE *input = fopen(argv[1], "rb");
  if(!input) {
    perror(argv[1]);
    return 2;
  }
  uint64_t species;
  const unsigned int endpoints
        = neutrino_fixture_endpoints(input, "GHLNEPS1", neps_reference_count);
  if(!endpoints || !neutrino_fixture_read_u64(input, &species)
     || species != NEPS_REFERENCE_SPECIES) {
    fprintf(stderr, "Invalid NEPS fixture header in %s\n", argv[1]);
    fclose(input);
    return 2;
  }
  ghl_m1_neutrino_rates first_rates = { 0 };
  int failures = 0;
  int accuracy_failures = 0;
  const double accuracy_tolerance = 0.005;
  errs E[3] = { 0 };
  int sign_mismatch = 0, direction_violations = 0, bound_activations = 0,
      bound_violations = 0;
  int boundary_fail_wrong = 0, boundary_success_wrong = 0, boundary_tx_violations = 0;
  int cache_byte_mismatch = 0, cache_field_mismatch = 0, equilibrium_moment_failures = 0;
  unsigned long cache_hits = 0, cache_evals = 0;
  double max_eq_rel_n = 0.0, max_eq_rel_J = 0.0;
  vec map_lam, map_drag;
  memset(&map_lam, 0, sizeof map_lam);
  memset(&map_drag, 0, sizeof map_drag);

  ghl_m1_neutrino_inelastic_workspace ws;
  memset(&ws, 0, sizeof ws);

  size_t s = 0;
  neps_reference_case c;
  double baseline_T = 0.;
  while(s < neps_reference_count * endpoints) {
    if(!read_case(input, &c) || c.id != s / endpoints || c.klass > 2
       || c.expected_fail > 1) {
      fprintf(stderr, "Invalid NEPS fixture row %zu in %s\n", s, argv[1]);
      fclose(input);
      return 2;
    }
    if(s % endpoints == 0) {
      baseline_T = c.T_MeV;
    }
    else if(c.T_MeV == baseline_T) {
      fprintf(
            stderr, "Repeated NEPS material temperature at pair %llu in %s\n",
            (unsigned long long)c.id, argv[1]);
      fclose(input);
      return 2;
    }
    ghl_m1_neutrino_rates r = make_rates(&c);
    if(s == 0) {
      first_rates = r;
    }
    ++s;

    /* transactional sentinel: failures must leave output bytes unchanged */
    ghl_m1_neutrino_inelastic_coefficients out;
    memset(&out, 0xAB, sizeof out);
    const ghl_error_codes_t rc
          = ghl_m1_compute_neutrino_inelastic_coefficients(&r, c.J_code, c.n_code, &out);

    if(c.expected_fail) {
      if(rc == ghl_success) {
        ++boundary_fail_wrong;
      }
      else {
        ghl_m1_neutrino_inelastic_coefficients sentinel;
        memset(&sentinel, 0xAB, sizeof sentinel);
        if(memcmp(&out, &sentinel, sizeof out) != 0) {
          ++boundary_tx_violations;
        }
      }
      continue;
    }
    if(rc != ghl_success) {
      if(c.klass == 2) {
        ++boundary_success_wrong;
      }
      else {
        fprintf(stderr, "unexpected production failure state %zu rc %d\n", s - 1, rc);
        ++failures;
      }
      continue;
    }

    const int k = c.klass;
    const double relaxation_error = fabs(out.energy_relaxation / c.lambda_code - 1.0);
    const double drag_error = fabs(out.momentum_relaxation / c.drag_code - 1.0);
    /* Use a scale that stays positive at LTE, where the net source vanishes. */
    const double source_error
          = fabs(out.energy_source - c.Q_code) / (c.lambda_code * c.J_eq_code);
    if(!(relaxation_error <= accuracy_tolerance && drag_error <= accuracy_tolerance
         && source_error <= accuracy_tolerance)) {
      fprintf(
            stderr,
            "NEPS %s row %zu exceeds %.3g: relaxation %.9g, drag %.9g, "
            "normalized energy source %.9g\n",
            argv[1], s - 1, accuracy_tolerance, relaxation_error, drag_error,
            source_error);
      ++accuracy_failures;
    }
    push(&E[k].lambda_, relaxation_error);
    push(&E[k].drag, drag_error);
    push(&E[k].jeq, fabs(out.J_eq_number / c.J_eq_code - 1.0));
    /* algebraic coherence of the struct fields */
    const double q_expect = out.energy_relaxation * (out.J_eq_number - c.J_code);
    if(q_expect != 0.0) {
      push(&E[k].qsrc, fabs(out.energy_source / q_expect - 1.0));
    }
    push(&E[k].qnorm, source_error);
    push(&E[k].theta, fabs(out.temperature_ratio / c.theta - 1.0));
    push(&E[k].eta_eq, c.eta_eq != 0.0
                             ? fabs(out.eta_number_equilibrium / c.eta_eq - 1.0)
                             : fabs(out.eta_number_equilibrium));

    /* independent equilibrium-moment boundary function */
    double neq_out = 0.0, jeq_out2 = 0.0;
    const double multiplicity = r.species == ghl_m1_neutrino_nux ? 4.0 : 1.0;
    if(ghl_m1_neutrino_inelastic_equilibrium_moments(
             c.T_MeV, c.eta_eq, multiplicity, &neq_out, &jeq_out2)
       != ghl_success) {
      ++equilibrium_moment_failures;
    }
    else {
      const double rn = fabs(neq_out / c.n_eq_code - 1.0),
                   rJ = fabs(jeq_out2 / c.J_eq_code - 1.0);
      if(rn > max_eq_rel_n) {
        max_eq_rel_n = rn;
      }
      if(rJ > max_eq_rel_J) {
        max_eq_rel_J = rJ;
      }
      push(&E[k].neq, rn);
    }

    /* sign semantics on the production energy source */
    if(fabs(c.theta - 1.0) > 1e-6) {
      if((out.energy_source > 0.0) != (c.Q_code > 0.0)) {
        ++sign_mismatch;
      }
      if((c.Q_code > 0.0) != (c.theta < 1.0)) {
        ++direction_violations;
      }
    }
    /* momentum safeguard: Q + Gamma*J >= 0 within float roundoff of the
     * explicitly enforced bound; activation is only counted from the flag. */
    if(out.momentum_bound_applied) {
      ++bound_activations;
    }
    if(out.energy_source + out.momentum_relaxation * c.J_code
       < -4.0 * DBL_EPSILON * fabs(out.energy_source)) {
      ++bound_violations;
    }

    /* cached vs uncached byte parity; second identical call exercises hit path */
    ghl_m1_neutrino_inelastic_coefficients wc1, wc2;
    memset(&wc1, 0, sizeof wc1);
    memset(&wc2, 0, sizeof wc2);
    if(ghl_m1_neutrino_inelastic_coefficients_with_workspace(
             &r, c.J_code, c.n_code, &wc1, &ws)
             != ghl_success
       || ghl_m1_neutrino_inelastic_coefficients_with_workspace(
                &r, c.J_code, c.n_code, &wc2, &ws)
                != ghl_success) {
      ++failures;
    }
    else {
      if(memcmp(&wc1, &out, sizeof out) != 0 || memcmp(&wc2, &wc1, sizeof wc1) != 0) {
        ++cache_byte_mismatch; /* non-physical padding diagnostic only; named fields are
                                  the contract */
      }
      if(!same_coeff_fields(&wc1, &out) || !same_coeff_fields(&wc2, &wc1)) {
        ++cache_field_mismatch;
      }
    }

    if(r.species == ghl_m1_neutrino_nux) {
      measure_heavy_table_error(&c, &map_lam, &map_drag);
    }
  }
  const bool complete = fgetc(input) == EOF && !ferror(input);
  fclose(input);
  if(!complete) {
    fprintf(stderr, "Unexpected data after the NEPS cases in %s\n", argv[1]);
    return 2;
  }
  cache_hits = ws.hits;
  cache_evals = ws.evaluations;

  /* vacuum / inconsistent / disabled fallback at the real API boundary */
  ghl_m1_neutrino_rates r0 = first_rates;
  ghl_m1_neutrino_inelastic_coefficients z;
  memset(&z, 0xAB, sizeof z);
  const int vacuum_ok = ghl_m1_compute_neutrino_inelastic_coefficients(&r0, 0.0, 0.0, &z)
                              == ghl_success
                        && z.energy_relaxation == 0.0 && z.momentum_relaxation == 0.0
                        && z.energy_source == 0.0;
  memset(&z, 0xAB, sizeof z);
  const int inconsistent_tx
        = ghl_m1_compute_neutrino_inelastic_coefficients(&r0, 1.0, 0.0, &z)
          != ghl_success;
  ghl_m1_neutrino_inelastic_coefficients zref;
  memset(&zref, 0xAB, sizeof zref);
  const int tx_ok = memcmp(&z, &zref, sizeof z) == 0;
  ghl_m1_neutrino_rates rd = first_rates;
  rd.inelastic_scattering = false;
  ghl_m1_neutrino_inelastic_coefficients zd;
  const int disabled_ok
        = ghl_m1_compute_neutrino_inelastic_coefficients(&rd, r0.J_eq, r0.n_eq, &zd)
                == ghl_success
          && zd.energy_relaxation == 0.0 && zd.momentum_relaxation == 0.0
          && zd.energy_source == 0.0 && zd.J_eq_number == 0.0;

  FILE *f = fopen(out_path, "w");
  if(!f) {
    perror(out_path);
    return 2;
  }
  const char *names[3] = { "offgrid", "sign", "boundary" };
  fprintf(f, "{\n  \"production_measured\": {\n");
  int first = 1;
  struct field {
    const char *name;
    vec *v;
  };
  for(int k = 0; k < 3; ++k) {
    if(!E[k].lambda_.n) {
      continue;
    }
    fprintf(
          f, "%s\n    \"%s\": {\"count\": %zu", first ? "" : ",", names[k],
          E[k].lambda_.n);
    first = 0;
    struct field fs[7] = { { "lambda", &E[k].lambda_ },
                           { "drag", &E[k].drag },
                           { "J_eq_number", &E[k].jeq },
                           { "energy_source_vs_product", &E[k].qsrc },
                           { "energy_source_vs_reference_normalized", &E[k].qnorm },
                           { "temperature_ratio", &E[k].theta },
                           { "eta_number_equilibrium", &E[k].eta_eq } };
    for(int m = 0; m < 7; ++m) {
      vec *v = fs[m].v;
      if(!v->n) {
        continue;
      }
      qsort(v->v, v->n, sizeof(double), cmp_double);
      double s1 = 0.0, s2 = 0.0;
      for(size_t i = 0; i < v->n; ++i) {
        s1 += v->v[i];
        s2 += v->v[i] * v->v[i];
      }
      fprintf(
            f,
            ", \"%s\": {\"max_rel\": %.17g, \"mean_rel\": %.17g, \"rms_rel\": %.17g, "
            "\"p95_rel\": %.17g}",
            fs[m].name, v->v[v->n - 1], s1 / v->n, sqrt(s2 / v->n), v->v[qidx(v->n)]);
    }
    fprintf(
          f, ", \"equilibrium_moments_max_rel_n_and_J\": [%.17g, %.17g]}", max_eq_rel_n,
          max_eq_rel_J);
  }
  fprintf(f, "\n  },\n  \"map_only_adapter_evidence\": {");
  if(map_lam.n) {
    qsort(map_lam.v, map_lam.n, sizeof(double), cmp_double);
    qsort(map_drag.v, map_drag.n, sizeof(double), cmp_double);
    double s1 = 0, s2 = 0;
    for(size_t i = 0; i < map_lam.n; ++i) {
      s1 += map_lam.v[i];
      s2 += map_lam.v[i] * map_lam.v[i];
    }
    fprintf(
          f, "\n    \"note\": \"test-local interpolation of production table data vs "
             "reference dimensionless rates; isolates map error from FD/units path\",");
    fprintf(
          f,
          "\n    \"count\": %zu, \"lambda\": {\"max_rel\": %.17g, \"mean_rel\": %.17g, "
          "\"rms_rel\": %.17g, \"p95_rel\": %.17g},",
          map_lam.n, map_lam.v[map_lam.n - 1], s1 / map_lam.n, sqrt(s2 / map_lam.n),
          map_lam.v[qidx(map_lam.n)]);
    s1 = 0;
    s2 = 0;
    for(size_t i = 0; i < map_drag.n; ++i) {
      s1 += map_drag.v[i];
      s2 += map_drag.v[i] * map_drag.v[i];
    }
    fprintf(
          f,
          "\n    \"drag\": {\"max_rel\": %.17g, \"mean_rel\": %.17g, \"rms_rel\": "
          "%.17g, \"p95_rel\": %.17g}",
          map_drag.v[map_drag.n - 1], s1 / map_drag.n, sqrt(s2 / map_drag.n),
          map_drag.v[qidx(map_drag.n)]);
  }
  fprintf(f, "\n  },\n  \"structural\": {\n");
  fprintf(
        f, "    \"sign_production_matches_reference_violations\": %d,\n", sign_mismatch);
  fprintf(f, "    \"documented_direction_violations\": %d,\n", direction_violations);
  fprintf(f, "    \"momentum_bound_activations\": %d,\n", bound_activations);
  fprintf(f, "    \"momentum_safeguard_violations\": %d,\n", bound_violations);
  fprintf(f, "    \"boundary_expected_fail_wrong\": %d,\n", boundary_fail_wrong);
  fprintf(f, "    \"boundary_expected_success_wrong\": %d,\n", boundary_success_wrong);
  fprintf(f, "    \"boundary_transaction_violations\": %d,\n", boundary_tx_violations);
  fprintf(f, "    \"equilibrium_moment_failures\": %d,\n", equilibrium_moment_failures);
  fprintf(
        f, "    \"cached_vs_uncached_padding_memcmp_diagnostic\": %d,\n",
        cache_byte_mismatch);
  fprintf(f, "    \"cached_vs_uncached_field_mismatches\": %d,\n", cache_field_mismatch);
  fprintf(
        f, "    \"workspace_hits\": %lu, \"workspace_evaluations\": %lu,\n", cache_hits,
        cache_evals);
  fprintf(f, "    \"vacuum_zero_success\": %s,\n", vacuum_ok ? "true" : "false");
  fprintf(
        f, "    \"inconsistent_rejected_transactional\": %s,\n",
        (inconsistent_tx && tx_ok) ? "true" : "false");
  fprintf(
        f, "    \"disabled_zero_success\": %s\n  }\n}\n",
        disabled_ok ? "true" : "false");
  fclose(f);

  const int structural_fail = failures + sign_mismatch + direction_violations
                              + bound_violations + boundary_fail_wrong
                              + boundary_success_wrong + boundary_tx_violations
                              + equilibrium_moment_failures + cache_field_mismatch
                              + !vacuum_ok + !(inconsistent_tx && tx_ok) + !disabled_ok;
  printf(
        "structural failures: %d (measured production errors in %s)\n", structural_fail,
        out_path);
  printf("accuracy failures: %d\n", accuracy_failures);
  return structural_fail || accuracy_failures ? 1 : 0;
}
