#ifndef NEUTRINO_FIXTURE_IO_H_
#define NEUTRINO_FIXTURE_IO_H_

#include "ghl_unit_tests.h"
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Each file holds one endpoint, with a native int count and binary64 rows. */
static inline FILE *open_neutrino_fixture(const char *path, int cases) {
  FILE *file = fopen_with_check(path, "rb");
  int count;
  if(fread(&count, sizeof count, 1, file) != 1 || count != cases) {
    ghl_error("Expected %d cases in %s\n", cases, path);
  }
  return file;
}

/* The argument gives the unperturbed file. Read its partner from the same directory. */
static inline void open_neutrino_pair(const char *path, int cases, FILE *files[2]) {
  const char suffix[] = "_unperturbed.bin";
  const size_t length = strlen(path);
  if(length < sizeof suffix - 1 || strcmp(path + length - (sizeof suffix - 1), suffix)) {
    ghl_error("Expected a path ending in %s, got %s\n", suffix, path);
  }
  char *other = malloc(length + 1);
  if(!other) {
    ghl_error("Cannot allocate the perturbed reference path\n");
  }
  const size_t prefix = length - (sizeof suffix - 1);
  memcpy(other, path, prefix);
  strcpy(other + prefix, "_perturbed.bin");
  files[0] = open_neutrino_fixture(path, cases);
  files[1] = open_neutrino_fixture(other, cases);
  free(other);
}

static inline void close_neutrino_fixture(FILE *file, const char *path) {
  if(fgetc(file) != EOF || ferror(file)) {
    ghl_error("Unexpected data or read failure at the end of %s\n", path);
  }
  fclose(file);
}

static inline bool neutrino_fixture_read_double(FILE *file, double *value) {
  return fread(value, sizeof *value, 1, file) == 1;
}

#endif
