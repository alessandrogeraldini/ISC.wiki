The **Island Sensitivity Code (ISC)** calculates the island width and Residue, which are two different measures of island size, and the gradients of these quantities with respect to any magnetic field parameter. (The residue and its gradient can be calculated for any periodic magnetic field line, even when it is not an O point/island center.) The only thing needed is a magnetic field function, along with first and second spatial derivatives in the poloidal plane, and the magnetic field gradient function, which calculates the gradient of the magnetic field and its first spatial derivative in the poloidal plane with respect to any of the magnetic field parameters.

# Outline of scripts and functions
## analyze.c
function for analyzing a magnetic configuration and its islands.
## optimize.c
function for optimizing a magnetic configuration and its islands. At the moment it is very basic and can handle only simple optimizations, thus it needs to be heavily updated or replaced for optimizations over more parameters.
## magfield.c several functions are included here:
### **fetchparams()**: takes no arguments; returns a structure of type **fieldparams** containing all the  information necessary to evaluate the magnetic field. Currenly three magnetic field types are treated: **Reim, heli, coil** which stand for Reiman, helical, coils.
