#!/bin/bash

. ../MasterTest.sh

TESTNAME='Best-fit RMSD selection warnings'
Requires maxthreads 1

CleanFiles fit.in fit.dat align-*.out rms-*.out rotate-*.out avg-*.out avg-*.c?.pdb dme-*.out

TOP='three_atoms.pdb'
INPUT='fit.in'

RecordFitWarning() {
    local CaseLog="$1.out"
    CPPTRAJ_OUTPUT="$CaseLog" RunCpptraj "$1"
    if [ -z "$CPPTRAJ_OUTPUT" ]; then
        cat "$CaseLog"
    fi
    local Warnings
    Warnings=$(grep -c 'Less than 3 atoms selected for best-fit RMSD' "$CaseLog")
    printf '%s %s\n' "$1" "$Warnings" >> fit.dat
}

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
    RecordFitWarning "$FitCase"
done

TOP='chain.pdb'
for FitCase in rotate-two rotate-three; do
    case "$FitCase" in
        rotate-two)   Masks='@2 @3 @4 @5' ;;
        rotate-three) Masks='@3 @4 @5 @6' ;;
    esac
    cat > "$INPUT" <<EOF
loadcrd chain.pdb 1 1 name FitCoords
rotatedihedral crdset FitCoords increment 30 $Masks
EOF
    RecordFitWarning "$FitCase"
done

for FitCase in avg-two avg-three dme-two dme-three dme-no-clusters; do
    StripCommand=''
    case "$FitCase" in
        avg-two)         StripCommand='strip @3-6'
                         ClusterCommand='hieragglo clusters 2 rms nofit @1-2 avgout avg-two avgfmt pdb' ;;
        avg-three)       StripCommand='strip @4-6'
                         ClusterCommand='hieragglo clusters 2 rms nofit @1-2 avgout avg-three avgfmt pdb' ;;
        dme-two)         ClusterCommand='hieragglo clusters 2 dme @1-2 bestrep centroid' ;;
        dme-three)       ClusterCommand='hieragglo clusters 2 dme @1-3 bestrep centroid' ;;
        dme-no-clusters) ClusterCommand='dbscan minpoints 6 epsilon 0.01 dme @1-2' ;;
    esac
    cat > "$INPUT" <<EOF
trajin chain.pdb
$StripCommand
createcrd FitCoords
run
runanalysis cluster crdset FitCoords $ClusterCommand
EOF
    RecordFitWarning "$FitCase"
done

DoTest fit.dat.save fit.dat
EndTest
