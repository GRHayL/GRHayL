#include "ghl_nrpyeos_tabulated.h"

int NRPyEOS_tabulated_get_index_T(
      const ghl_eos_parameters *restrict eos,
      const double T) {
  if(!isfinite(T) || T <= 0.0 || eos->N_T < 2 || eos->table_logT == NULL) {
    return -1;
  }
  const double *lt = eos->table_logT;
  const int last = eos->N_T - 1;
  const double x = log(T);
  if((x < lt[0] && T != exp(lt[0])) || (x > lt[last] && T != exp(lt[last]))) {
    return -1;
  }
  if(T == eos->table_T_max || x >= lt[last]) {
    return last;
  }
  const double dx = lt[1] - lt[0];
  if(!isfinite(dx) || dx <= 0.0) {
    return -1;
  }
  const double index = (x - lt[0]) / dx;
  if(!isfinite(index)) {
    return -1;
  }
  int i = (int)fmin(fmax(index, 0.0), last - 1);
  while(i > 0 && lt[i] > x) {
    i--;
  }
  while(i < last - 1 && lt[i + 1] <= x) {
    i++;
  }
  return i;
}
