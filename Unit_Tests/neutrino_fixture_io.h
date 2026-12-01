#ifndef NEUTRINO_FIXTURE_IO_H
#define NEUTRINO_FIXTURE_IO_H

#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* Match the radiation fixtures' packed little-endian representation. */
static inline bool neutrino_fixture_read_u64(FILE *file, uint64_t *value) {
  unsigned char bytes[8];
  if(fread(bytes, 1, sizeof bytes, file) != sizeof bytes) return false;
  *value = 0;
  for(size_t i = 0; i < sizeof bytes; ++i) {
    *value |= (uint64_t)bytes[i] << (8 * i);
  }
  return true;
}

static inline bool neutrino_fixture_read_double(FILE *file, double *value) {
  uint64_t bits;
  if(sizeof *value != sizeof bits || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024
     || !neutrino_fixture_read_u64(file, &bits)) return false;
  memcpy(value, &bits, sizeof bits);
  return true;
}

static inline bool neutrino_fixture_read_header(
      FILE *file, const char *magic, uint64_t count) {
  char stored_magic[8];
  uint64_t stored_count;
  return fread(stored_magic, 1, sizeof stored_magic, file) == sizeof stored_magic
         && memcmp(stored_magic, magic, sizeof stored_magic) == 0
         && neutrino_fixture_read_u64(file, &stored_count) && stored_count == count;
}

#endif
