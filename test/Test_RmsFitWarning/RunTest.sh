#!/bin/bash

. ../MasterTest.sh

CleanFiles fit.in fit.dat align-two.out align-three.out rms-nofit.out rms-fit.out

TESTNAME='Best-fit RMSD selection warnings'
TOP='three_atoms.pdb'
INPUT='fit.in'

for FitCase in align-two align-three rms-nofit rms-fit; do
    case "$FitCase" in
        align-two)   FitCommand='align @1-2 first' ;;
        align-three) FitCommand='align @1-3 first' ;;
        rms-nofit)   FitCommand='rms @1-2 first nofit' ;;
        rms-fit)     FitCommand='rms @1-2 first' ;;
    esac
    cat > "$INPUT" <<EOF
trajin three_atoms.pdb
$FitCommand
run
EOF
    CPPTRAJ_OUTPUT="$FitCase.out"
    RunCpptraj "$FitCase"
    Warnings=$(grep -c 'Less than 3 atoms selected for best-fit RMSD' "$CPPTRAJ_OUTPUT")
    printf '%s %s\n' "$FitCase" "$Warnings" >> fit.dat
done

DoTest fit.dat.save fit.dat
EndTest
