Running Alexandria force field simulations with OpenMM
------------------------------------------------------
In this folder you find a python script that can be used to run OpenMM
(once you have installed it). The system is a sodium chloride crystal using
the force field due to Walz et al.
https://doi.org/10.1021/acs.jctc.8b00507

Use the python script with the following flags:

```
./run.py
```

As examples the following files are provided:
+ your_coordinate_file.pdb: MX_1000.pdb (a NaCl crystal lattice)
+ your_simulation_settings_file.dat: simulation.dat (a file specifying simulation settings)
+ your_force_field_parameter_file.xml  openmm_ff.xml (an example of an OpenMM compatible force field file that can be generated using alexandria gentop)

The file openmm_ff.xml was made from the force field
Inorganic/AlkaliHalides-Walz2018a-WBHAM.xml of the
[ForceFields repository](https://github.com/AlexandriaChemistry/ForceFields)
and a file ions.pdb with one of each alkali and halide ion:
```
alexandria gentop -ff AlkaliHalides-Walz2018a-WBHAM.xml -f ions.pdb -openmm openmm_ff.xml
```
The python interface reads the files that the alexandria of the same
version writes; a file of an older version has to be made again.

The last potential energy in output.txt should be similar to
```
Potential energy = -394933 kJ/mol.
```
The simulation starts with random velocities, therefore the numbers differ
between runs.

Proceed at your own risk and modify the scripts to your needs.

[OpenMM documentation](http://docs.openmm.org/development/userguide/).

[Generic information on OpenMM](https://openmm.org).



