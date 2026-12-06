#!/usr/bin/env bash
# TEMPLATE ONLY. Review force-field and protocol choices for your system.
# Required input: protein.pdb; optional ligand parameterization is not covered here.
set -euo pipefail

# 1) Generate topology (choose a force field appropriate to your research question)
gmx pdb2gmx -f protein.pdb -o processed.gro -water tip3p

# 2) Define box and solvate
gmx editconf -f processed.gro -o boxed.gro -c -d 1.0 -bt dodecahedron
gmx solvate -cp boxed.gro -cs spc216.gro -o solvated.gro -p topol.top

# 3) Add ions: create ions.mdp yourself with suitable integrator/cutoffs
gmx grompp -f ions.mdp -c solvated.gro -p topol.top -o ions.tpr
gmx genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral

# 4) Energy minimization, NVT, NPT and production
# Supply validated em.mdp, nvt.mdp, npt.mdp and md.mdp files.
gmx grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -deffnm em
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -p topol.top -o npt.tpr
gmx mdrun -deffnm npt
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -deffnm md

# Export trajectory and matching reference topology for MDTraj
gmx trjconv -s md.tpr -f md.xtc -o production.xtc -pbc mol -center
