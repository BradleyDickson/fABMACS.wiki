# Soluble protein-ligand

This tutorial will guide users through the process of setting up, performing and evaluating biased molecular dynamic simulations for a protein-ligand simulation system. Specifically, we will replicate the studies of BRD4 (bromodomain-containing protein 4) binding to a clinically relevant inhibitor published in the [fABMACS manuscript](http://scitation.aip.org/content/aip/journal/jcp/145/15/10.1063/1.4964776). This guide assumes familiarity with GROMACS and will not cover basic ligand parameterization nor system construction/equilibration (we refer users to the GROMACS tutorials for these steps). 

As fABMACS can be used to efficiently sample the free energy landscape of ligand binding for both known and unknown poses, two walkthrough are provided below to illustrate usage of different restraint types to explore both scenarios. In the first we assume that a crystallographic bound is available and in the second we assume that there is no crystallographic bound is available.

**Before proceeding, do not use a fABMACS during EM/NVT/NPT equilibration steps**

## Ligand 