# Soluble protein-ligand

This tutorial will guide users through the process of setting up, performing and evaluating adaptively biased molecular dynamic (aBMD) simulations for a protein-ligand simulation system. Specifically, we will replicate the studies of BRD4 (bromodomain-containing protein 4) binding to a clinically relevant inhibitor published in the [fABMACS manuscript](http://scitation.aip.org/content/aip/journal/jcp/145/15/10.1063/1.4964776). This guide assumes basic familiarity with VMD and GROMACS and will not cover basic ligand parameterization nor system construction/equilibration (we refer users to VMD or GROMACS tutorials for these steps). 

As fABMACS can be used to efficiently sample the free energy landscape of ligand binding for both known and unknown poses, two walkthroughs are provided below to illustrate usage of different restraint types to explore both scenarios. In the first we assume that a crystallographic position of the protein-ligand compex is available and in the second we assume that no crystallographic bound is available.

**Before aBMD simulation, do not use a fABMACS during EM/NVT/NPT equilibration steps**

## Crystallographic pose available
Because a crystallographic pose of the protein-ligand complex is avalible, we will employ a cylindrical restraint on the ligand over the binding pocket to both reduce the sampling space (eliminate unneeded degrees of freedom) and increase the efficiency of ligand binding/unbinding events with the protein. The corresponding [isob.gro](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/isob.gro) and [isob.cpt](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/isob.cpt) files for this tutorial can be f

### Step 1: Define the cylinder coordinates
* After NPT equilibration with native GROMACS (*Not fABMACS*), open the resulting `npt.gro` in VMD and display both the protein and ligand.
* In either the VMD terminal window or Tk console, display the periodic box with `pdb box_draw`
* 