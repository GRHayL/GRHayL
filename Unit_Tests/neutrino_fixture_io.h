#ifndef NEUTRINO_FIXTURE_IO_H_
#define NEUTRINO_FIXTURE_IO_H_

#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* Match the radiation fixtures' packed little-endian representation. */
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

/* Both formats store the case count. Version 2 stores two adjacent
 * endpoints per case, baseline first. Version 1 stores one endpoint. */
static inline unsigned int neutrino_fixture_endpoints(
      FILE *file, const char *version_one_magic, uint64_t count) {
  char magic[8];
  uint64_t stored_count;
  if(fread(magic, 1, sizeof magic, file) != sizeof magic
     || memcmp(magic, version_one_magic, 7) != 0
     || !neutrino_fixture_read_u64(file, &stored_count) || stored_count != count) {
    return 0;
  }
  if(magic[7] == '1') {
    return 1;
  }
  if(magic[7] == '2') {
    return 2;
  }
  return 0;
}

#endif // NEUTRINO_FIXTURE_IO_H_
