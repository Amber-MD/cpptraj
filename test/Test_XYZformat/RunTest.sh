#!/bin/bash

. ../MasterTest.sh

CleanFiles xyz.in tz2.xyz test1.crd.save test?.crd tz2.st.xyz tz2.nt.at.xyz \
           tz2.nt.xyz tz2.mt.at.xyz tz2.mt.xyz traj.crd cpptraj.traj.xyz test-dataset-*.crd

TESTNAME='XYZ format tests'
Requires notparallel

INPUT='-i xyz.in'

UNITNAME='XYZ format write'
cat > xyz.in <<EOF
parm ../tz2.parm7
trajin ../tz2.crd 1 10
trajout test1.crd.save crd
# Single title, atom-xyz
trajout tz2.xyz                          ftype atomxyz
# Single title, xyz
trajout tz2.st.xyz    titletype single   ftype xyz
# No title, atom-xyz
trajout tz2.nt.at.xyz titletype none     ftype atomxyz prec 3
# No title, xyz
trajout tz2.nt.xyz    titletype none     ftype xyz
# Multi title, atom-xyz
trajout tz2.mt.at.xyz titletype perframe ftype atomxyz
# Multi title, xyz
trajout tz2.mt.xyz    titletype perframe ftype xyz width 12 prec 4
EOF
RunCpptraj "$UNITNAME"

UNITNAME='Atom XYZ format read'
N=1
for FILE in tz2.xyz tz2.st.xyz tz2.nt.at.xyz tz2.nt.xyz tz2.mt.at.xyz tz2.mt.xyz ; do
  if [ $N -eq 6 ] ; then
    as_arg='as xyz'
  else
    as_arg=''
  fi
  cat > xyz.in <<EOF
parm ../tz2.parm7
trajin $FILE $as_arg
trajout test$N.crd
EOF
  RunCpptraj "$UNITNAME, test $N"
  DoTest test1.crd.save test$N.crd
  cat > xyz.in <<EOF
parm ../tz2.parm7
loadtraj $FILE name XYZ $as_arg
crdout XYZ test-dataset-$N.crd crd
EOF
  RunCpptraj "XYZ trajectory data set, test $N"
  DoTest test1.crd.save test-dataset-$N.crd
  ((N++))
done

# Read Standard format, With box coords in comments
cat > xyz.in <<EOF
parm waters.prmtop
trajin traj.xyz
trajout traj.crd
EOF
RunCpptraj "Read regular XYZ format with box info in comments."
DoTest traj.crd.save traj.crd
cat > xyz.in <<EOF
parm waters.prmtop
loadtraj traj.xyz name XYZ
crdout XYZ test-dataset-standard.crd crd
EOF
RunCpptraj "Regular XYZ trajectory data set with box info."
DoTest traj.crd.save test-dataset-standard.crd

# Write standard format, with box coords in comments
cat > xyz.in <<EOF
parm waters.prmtop
trajin traj.xyz
trajout cpptraj.traj.xyz 
#trajout cpptraj.nobox.xyz ftype namexyz nobox 
EOF
RunCpptraj "Write regular XYZ format with box info in comments."
DoTest traj.xyz cpptraj.traj.xyz

EndTest
exit 0
