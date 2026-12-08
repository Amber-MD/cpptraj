#ifndef INC_RMSFITWARNING_H
#define INC_RMSFITWARNING_H
#include "CpptrajStdio.h"

/** Report an atom selection that cannot populate the best-fit covariance matrix. */
inline bool WarnIfTooFewFitAtoms(int selectedAtoms) {
  if (selectedAtoms >= 3) return false;
  mprintf("Warning: Less than 3 atoms selected for best-fit RMSD. Cannot fully\n"
          "Warning:   populate the coordinate covariance matrix.\n");
  return true;
}
#endif
