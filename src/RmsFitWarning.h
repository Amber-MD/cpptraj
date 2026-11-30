#ifndef INC_RMSFITWARNING_H
#define INC_RMSFITWARNING_H
#include "CpptrajStdio.h"

/** Report an underdetermined best fit once when its atom selection is set up. */
inline bool WarnIfTooFewFitAtoms(int selectedAtoms) {
  if (selectedAtoms >= 3) return false;
  mprintf("Warning: Less than 3 atoms selected for best-fit RMSD. Cannot fully\n"
          "Warning:   populate the coordinate covariance matrix.\n");
  return true;
}
#endif
