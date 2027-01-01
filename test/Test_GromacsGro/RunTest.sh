#!/bin/bash

. ../MasterTest.sh

CleanFiles ptraj.in water.crd

TESTNAME='GROMACS GRO tests'

INPUT="-i ptraj.in"

UNITNAME='GRO file with blank line at the end'
CheckFor maxthreads 2
if [ $? -eq 0 ] ; then
  cat > ptraj.in <<EOF
parm water.pdb
trajin water.gro
trajout water.crd title "GRO test"
EOF
  RunCpptraj "$UNITNAME"
  DoTest water.crd.save water.crd
fi

EndTest
exit 0
