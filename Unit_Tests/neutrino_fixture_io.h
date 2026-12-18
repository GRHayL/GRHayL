#ifndef NEUTRINO_FIXTURE_IO_H_
#define NEUTRINO_FIXTURE_IO_H_

#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* Read packed little-endian radiation reference data. */
static inline bool neutrino_fixture_read_u64(FILE *file, uint64_t *value) {
  unsigned char bytes[8];
  if(fread(bytes, 1, sizeof bytes, file) != sizeof bytes) {
    return false;
  }
  *value = 0;
  for(size_t i = 0; i < sizeof bytes; ++i) {
    *value |= (uint64_t)bytes[i] << (8 * i);
  }
  return true;
}

static inline bool neutrino_fixture_read_double(FILE *file, double *value) {
  uint64_t bits;
  if(sizeof *value != sizeof bits || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024
     || !neutrino_fixture_read_u64(file, &bits)) {
    return false;
  }
  memcpy(value, &bits, sizeof bits);
  return true;
}

/*
 * Return one endpoint per V1 case. The LS220 capture reader handles the
 * GHLCCT01 exception separately because each case contains two endpoints.
 * V2 and V3 store adjacent baseline and perturbed endpoints. V3 keeps
 * distinct pairs and requires the reader to supply the expected case count.
 */
static inline unsigned int neutrino_fixture_layout(
      FILE *file,
      const char *version_one_magic,
      uint64_t count,
      uint64_t count_v3,
      uint64_t *cases) {
  char magic[8];
  uint64_t stored_count;
  if(fread(magic, 1, sizeof magic, file) != sizeof magic
     || memcmp(magic, version_one_magic, 7) != 0
     || !neutrino_fixture_read_u64(file, &stored_count)) {
    return 0;
  }
  const char version = magic[7];
  const bool v3 = version == '3';
  if(version < '1' || version > '3' || (v3 && count_v3 == 0)
     || stored_count != (v3 ? count_v3 : count)) {
    return 0;
  }
  *cases = stored_count;
  return version == '1' ? 1 : 2;
}

static inline unsigned int
neutrino_fixture_endpoints(FILE *file, const char *version_one_magic, uint64_t count) {
  uint64_t cases;
  return neutrino_fixture_layout(file, version_one_magic, count, 0, &cases);
}

#endif // NEUTRINO_FIXTURE_IO_H_
