/**
 * A spin multiplicity 2S + 1 needs 2S unpaired electrons, so it cannot exceed
 * the electron count plus one and has the other parity. The refusal names the
 * multiplicity, the charge, and the count the pseudopotentials leave.
 */
#include "cpmdc_spin_state.h"

#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <string.h>

#include <cmocka.h>

static void refuses(double electrons, double charge, int multiplicity,
                    const char *text) {
  char buf[512] = "";
  assert_int_equal(cpmdc_format_impossible_spin(buf, sizeof buf, electrons, charge,
                                                multiplicity),
                   1);
  assert_string_equal(buf, text);
}

static void accepts(double electrons, double charge, int multiplicity) {
  char buf[8] = "kept";
  assert_int_equal(cpmdc_format_impossible_spin(buf, sizeof buf, electrons, charge,
                                                multiplicity),
                   0);
  assert_string_equal(buf, "kept");
}

static void test_every_small_count(void **state) {
  (void)state;
  for (int n = 0; n <= 12; ++n) {
    for (int m = 1; m <= 16; ++m) {
      char buf[512];
      int possible = 0;
      for (int up = 0; up <= n; ++up)
        if (up >= n - up && 2 * up - n + 1 == m)
          possible = 1;
      assert_int_equal(cpmdc_format_impossible_spin(buf, sizeof buf, n, 0.0, m),
                       !possible);
    }
  }
}

static void test_parity(void **state) {
  (void)state;
  refuses(1.0, 0.0, 1,
          "the electron count does not allow multiplicity 1: the pseudopotentials "
          "and charge 0 leave 1 electron, and an odd count needs an even "
          "multiplicity");
  refuses(8.0, 0.0, 2,
          "the electron count does not allow multiplicity 2: the pseudopotentials "
          "and charge 0 leave 8 electrons, and an even count needs an odd "
          "multiplicity");
  refuses(7.0, 1.0, 1,
          "the electron count does not allow multiplicity 1: the pseudopotentials "
          "and charge 1 leave 7 electrons, and an odd count needs an even "
          "multiplicity");
}

static void test_more_unpaired_than_electrons(void **state) {
  (void)state;
  refuses(2.0, 0.0, 5,
          "the electron count does not allow multiplicity 5: it needs 4 unpaired "
          "electrons, and the pseudopotentials and charge 0 leave 2");
  refuses(0.0, 1.0, 2,
          "the electron count does not allow multiplicity 2: it needs 1 unpaired "
          "electron, and the pseudopotentials and charge 1 leave 0");
}

static void test_charge_beyond_the_electrons(void **state) {
  (void)state;
  refuses(-1.0, 2.0, 0,
          "charge 2 removes more electrons than the pseudopotentials have: -1 "
          "would be left");
}

static void test_no_named_state(void **state) {
  (void)state;
  accepts(1.0, 0.0, 0);
  accepts(2.0, 0.0, 0);
  accepts(0.0, 1.0, 1);
  refuses(2.0, 0.0, -3, "multiplicity -3 is not possible: 2S + 1 is at least 1");
}

/* CPMD reads a fractional charge from a raw deck. Such a count has no parity. */
static void test_fractional_count(void **state) {
  (void)state;
  accepts(1.5, 0.5, 1);
  accepts(1.5, 0.5, 2);
  refuses(1.5, 0.5, 3,
          "the electron count does not allow multiplicity 3: it needs 2 unpaired "
          "electrons, and the pseudopotentials and charge 0.5 leave 1.5");
}

int main(void) {
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_every_small_count),
      cmocka_unit_test(test_parity),
      cmocka_unit_test(test_more_unpaired_than_electrons),
      cmocka_unit_test(test_charge_beyond_the_electrons),
      cmocka_unit_test(test_no_named_state),
      cmocka_unit_test(test_fractional_count),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
