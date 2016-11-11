Written by Parker de Waal - 2016

This tutorial will guide users through the process of setting up, performing and evaluating mollified adaptive biasing potential (mABP) simulations for a protein-ligand simulation system. Specifically, we will replicate the studies of BRD4 (bromodomain-containing protein 4) binding to a clinically relevant inhibitor published in the [fABMACS manuscript](http://scitation.aip.org/content/aip/journal/jcp/145/15/10.1063/1.4964776). This guide assumes basic familiarity with VMD and GROMACS and will not cover basic [ligand parameterization] (http://www.swissparam.ch/) nor system construction/equilibration (we refer users to VMD or [GROMACS tutorials](http://www.bevanlab.biochem.vt.edu/Pages/Personal/justin/gmx-tutorials/complex/index.html) for these steps). 

As fABMACS can be used to efficiently sample the free energy landscape of ligand binding for both known and unknown poses, two walkthroughs are provided below to illustrate usage of different restraint types to explore both scenarios. In the first we assume that a [crystallographic pose of the protein-ligand complex](https://github.com/BradleyDickson/fABMACS/wiki/Soluble-protein-ligand-tutorial#beginning-from-ligand-bound-pose) is available and in the second [no crystallographic bound is available](https://github.com/BradleyDickson/fABMACS/wiki/Soluble-protein-ligand-tutorial#beginning-from-apo-pose) (the ligand will start in solution).

**Before mABP simulation, do not use a fABMACS during EM/NVT/NPT equilibration steps**

## Beginning from ligand bound pose
Because a crystallographic pose of the protein-ligand complex is avalible, we will employ a cylindrical restraint on the ligand over the binding pocket to both reduce the sampling space (eliminate unneeded entropy) and increase efficiency of ligand binding/unbinding events with the protein. The corresponding [isob.gro](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/isob.gro) and [isob.cpt](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/isob.cpt) files for this tutorial can be found [here](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/)

### Step 0: House-keeping
Within your simulation directory, make a new folder that will contain both fABMACS and your mABP simulation files. This will be referred to as the mABP folder for the rest of the guide.

### Step 1: Define the cylinder coordinates
* After NPT equilibration with native GROMACS (*Not fABMACS*), open the resulting `npt.gro` in VMD and display both the protein and ligand.
* In either the VMD terminal window or Tk console, display the periodic box with `pdb box_draw` which should render as blue box around your protein
* Change your VMD selection type to atoms by clicking `1` on your keyboard or by selecting `mouse->label->atoms` from your VMD main window. Visualizing a path that will become a cylinder, select any two atoms in your system and obtain their coordinates from the VMD terminal window.
For this example, I have selected two atoms from [isob.gro](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/isob.gro) within the ligand named `CAO` and `NAH` which are draw here as spheres: ![atomSelection](https://raw.githubusercontent.com/ParkerdeWaal/fABMACSTutorialImages/master/atomSelection.png)
* extract the X,Y,Z coordinates for each atom from the VMD terminal window
```
vmd > Info) picked atom: 
Info) ------------
Info) molecule id: 0
Info) trajectory frame: 0
Info) name: NAH
Info) type: NAH
Info) index: 2106
Info) residue: 125
Info) resname: LIG
Info) resid: 167
Info) chain: X
Info) segname: 
Info) x: 34.430000 <--- X coordinate
Info) y: 46.369999 <--- Y coordinate
Info) z: 24.580000 <--- Z coordinate
Info) picked atom: 
Info) ------------
Info) molecule id: 0
Info) trajectory frame: 0
Info) name: CAO
Info) type: CAO
Info) index: 2109
Info) residue: 125
Info) resname: LIG
Info) resid: 167
Info) chain: X
Info) segname: 
Info) x: 33.849998 <--- X coordinate
Info) y: 42.270000 <--- Y coordinate
Info) z: 28.629999 <--- Z coordinate
```
and draw your first cylinder by typing `draw cylinder {33.84 42.27 28.63} {34.43 46.37 24.58} radius 10  resolution 50` in the VMD terminal or Tk window. To make the cylinder transparent, type `draw material Transparent`.

* To extend the cylinder, use `ipython -i` [scaleLine.py](https://github.com/BradleyDickson/fABMACS/blob/master/fABscripts/scaleLine.py) (or any [other solution](http://stackoverflow.com/questions/25012103/extending-a-line-between-2-points-in-3d-space)) by setting `A = np.array([33.84,42.27,28.63])` and `B = np.array([34.43,46.37,24.58])` and running `extendB(6)`. The new coordinates for point B will be printed out to the console. Alternatively, use the following Tk console commands to extend the cylinder along a normal vector:

```
make a normal pointing at p1: n = (p1-p2)/|p1-p2|

then displace p1 by a stepsize d, along this normal:

the_new_p1 = p1+ d*n
```

* Visually inspect the new cylinder by typing `draw cylinder {33.84 42.27 28.63} {37.38 66.87 4.33} radius 10 resolution 50` in the VMD or Tk console:
![cylinder](https://github.com/ParkerdeWaal/fABMACSTutorialImages/blob/master/finalCylinder.png?raw=true)

*It often takes several tries to find the desired cylinder coordinates*

*If possible try and keep the ligand cylinder within the periodic image to prevent unwanted interactions with other images*

* In your mABP simulation folder, save the cylinder points as a text file named `cylpoints` where each line contains a coordinate in **nm**. So our `cylpoints` will contain:
```
3.384 
4.227 
2.863
3.738 
6.687 
0.433
```

### Step 2: Pick CV atoms and obtain reference positions
fABMACS currently supports two RMSD collective variables (CVs). To maximize computational performance, typically select 4 atoms per CV that both captures the relevant functional groups of the ligand and minimizes unneeded entropy by reducing the degrees of freedom (Tip: only use heavy atoms in CVs).

* Once again, click `1` on your keyboard or select `mouse->label->atoms` from your VMD main window and obtain atom ID's which will be printed to the VMD terminal or Tk console when selected. To capture the *puckering* of the 7-membered ring, two sets of 4 atoms were selected and highlighted below in *purple* (CV1) or *orange* (CV2). 

![CVsel](https://github.com/ParkerdeWaal/fABMACSTutorialImages/blob/master/CVsel.png?raw=true)

* For each atom in the CV, obtain the index and save the file to a .txt file
```
Info) picked atom: 
Info) ------------
Info) molecule id: 0
Info) trajectory frame: 0
Info) name: NAM
Info) type: NAM
Info) index: 2095 <---- Atom index here + 1 = 2096 (B/C VMD starts at 0)
Info) residue: 125
Info) resname: LIG
Info) resid: 167
Info) chain: X
Info) segname: 
Info) x: 32.139999
Info) y: 43.529999
Info) z: 27.530001
Info) Added new Atoms label LIG167:NAM
```
* For the above CVs, our atomlist will be: `2096 2098 2104 2102 2100 2106 2107 2108`

* With the CV list, edit the contents of `array` in [getReference.sh](https://github.com/BradleyDickson/fABMACS/blob/master/fABscripts/getReference.sh) and run `bash getReference.sh isob.gro > Reference`.  Move the reference file to the aMBD directory.

Step 3: Patching and building fABMACS
* Inside your mABP simulation folder, [download fABMACS](https://github.com/BradleyDickson/fABMACS) and make a new file in the top fABMACS directory named list. List will contain our atom list: `2096 2098 2104 2102 2100 2106 2107 2108`

* Following instructions in the [to build](https://github.com/BradleyDickson/fABMACS#to-build) section, we will patch with the follow command `./PATCHscript.sh 480 8 4 4 6 3 cylinder` where:
``` 
480 = the Number of bins that will span the CV space
8 = total number of atoms in the CVs
4 = the number of atoms in CV1
4 = the number of atoms in CV2
6 = the maximum value for any RMSD CV
3 = the RMSD at which point a harmonic restraint will be applied (keeps the ligand inside the cylinder without going out the top)
cylinder = cylinder restraint type
```

### Step 4: Selecting Parameters, generating restraints and Running fABMACS
At this point we should have the following files within our mABP folder: `cylpoints` & `Reference` as well as a folder containing our patched and compiled fABMACS. 

* Make a new file named `params.in` in the mABP folder and add the following information:
```
300.0
0.9
0.1
20.0
7.06275 7.06275 7.06275
1.3
20.0
0
```
Where 
```
300.0 = Simulation Temperature (K)
0.9 = b 
0.1 = c
20.0 = alpha
7.06275 7.06275 7.06275 = X,Y,Z dimensions of the simulation unit cell (nm)
1.3 = Cylinder radius (nm)
20.0 = power scale 
0 = new mABP simulation
```
For a detailed explanation of these values, users are encouraged to read the [fABMACS manuscript](http://scitation.aip.org/content/aip/journal/jcp/145/15/10.1063/1.4964776) and other [supporting literature](http://scitation.aip.org/content/aip/journal/jcp/143/23/10.1063/1.4937939). For general usage, most users will only need to adjust the `X,Y,Z` dimensions and the `cylinder radius`

* To prevent the protein from drifting within the simulation box, we typically restrain alpha carbons greater than 10 angstroms away from the ligand binding pocket. To aid in this process, use [restraintGen.py](https://github.com/BradleyDickson/fABMACS/blob/master/fABscripts/restraintGen.py) to automatically generate the restraint `.itp` file.

* To start fABMACS, simply run generate your TPR file as normal and run `./fABMACS/install/location/mdrun_mpi -deffnm BMDsim1`.
*While not required, mABP simulations are typically performed in the canonical NVT ensemble*

### Step 5: Analysis
Every 50,000 steps, fABMACS will update the following files with information regarding the simulations:
* fort.88 contains RMSD values for both CV1 and CV2. To plot with gnuplot: `plot'fort.88' u 1:2 w lp, 'fort.88' u 1:2 w lp`
* fort.81 contains XYZ formatted coordinates for the CV atoms (can be viewed in VMD by loading as an XYZ file and representing the atoms as VdW)
* freeE contains the 3d free energy landscape in kcal/mol. To plot with gnuplot `plot'freeE' u 1:2:3 w image`

## Beginning from apo pose
If a crystallographic pose of the ligand-bound state is unavailable, the ligand can be placed in the solvent and spherical restraint can be used to allow sampling of the entire ligand surface. This tutorial is largely the same and as such will only include how to define the sphere and how to compile fABMACS with spherical restraints. The corresponding [outside.gro](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/OUTside.gro) and [outside.cpt](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/OUTside.cpt) files for this tutorial can be found [here](https://github.com/BradleyDickson/fABMACS/blob/master/RUNdirs/RErun/).

### Step 1: Define the sphere coordinates
* After NPT equilibration with native GROMACS (*Not fABMACS*), open the resulting `npt.gro` in VMD and display both the protein and ligand.
* In either the VMD terminal window or Tk console, display the periodic box with `pdb box_draw` which should render as blue box around your protein
* Either select a central atom within the protein by by clicking `1` on your keyboard or by selecting `mouse->label->atoms` from your VMD main window, or calculate the center-of-geometry using the following VMD/Tk console commands: 
```
set sel [atomselect top "protein and name CA"]
measure center $sel	
```
* Draw a sphere by typing `draw sphere {35.06 35.48 35.38} radius 40 resolution 50` in the VMD or Tk console and visually inspect your system to make sure that the ligand is within the sphere and that there is ample room for the ligand to sample the complete protein surface: 

![sphere](https://raw.githubusercontent.com/ParkerdeWaal/fABMACSTutorialImages/master/sphere.png)

* In your mABP simulation folder, save the cylinder points as a text file named `sphpoints` where each line contains a coordinate in **nm**. So `sphpoints` will contain:
```
3.506 
3.548 
3.538
```
### Step 2: Generate reference position
* Similar to the above tutorial, one can use the [getReference.sh](https://github.com/BradleyDickson/fABMACS/blob/master/fABscripts/getReference.sh) script and run `bash getReference.sh isob.gro > Reference`. However, if you want to set the location of the probable binding site without the exact coordinates, use VMD and find a coordinate that represents the center of the ligand binding pocket space and set `Reference` to contain:
```
3.420 4.425 2.695
3.420 4.425 2.695
3.420 4.425 2.695
3.420 4.425 2.695
3.420 4.425 2.695
3.420 4.425 2.695
3.420 4.425 2.695
3.420 4.425 2.695
```
### Step 3: Patching and building fABMACS
* Inside your mABP simulation folder, [download fABMACS](https://github.com/BradleyDickson/fABMACS) and make a new file in the top fABMACS directory named list. List will contain our atom list: `2096 2098 2104 2102 2100 2106 2107 2108`

* Following instructions in the [to build](https://github.com/BradleyDickson/fABMACS#to-build) section, we will patch with the follow command `./PATCHscript.sh 480 8 4 4 6 6 sphere` where:
``` 
480 = the Number of bins that will span the CV space
8 = total number of atoms in the CVs
4 = the number of atoms in CV1
4 = the number of atoms in CV2
6 = the maximum value for any RMSD CV (must be larger than sphere to prevent artifacts)
6 = the RMSD at which point a harmonic restraint will be applied (must be larger than sphere to prevent artifacts)
sphere = sphere restraint type
```
### Step 4: Selecting Parameters, generating restraints and Running fABMACS
At this point we should have the following files within our mABP folder: `sphpoints` & `Reference` as well as a folder containing our patched and compiled fABMACS. 

* Make a new file named `params.in` in the mABP folder and add the following information:
```
300.0
0.9
0.1
20.0
7.06275 7.06275 7.06275
4.0
20.0
0
```
Where 
```
300.0 = Simulation Temperature (K)
0.9 = b 
0.1 = c
20.0 = alpha
7.06275 7.06275 7.06275 = X,Y,Z dimensions of the simulation unit cell (nm)
4.0 = sphere radius (nm)
20.0 = power scale 
0 = new mABP simulation
```
* To prevent the protein from drifting within the simulation box, we typically restrain a set of alpha carbons either distal from the hypothesized binding site or internal alpha carbons that do not contribute to the ligand binding surface.

* To start fABMACS, simply run generate your TPR file as normal and run `./fABMACS/install/location/mdrun_mpi -deffnm BMDsim1`.
*While not required, mABP simulations are typically performed in the canonical NVT ensemble*
