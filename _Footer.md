The **Island Sensitivity Code (ISC)** calculates the island width and Residue, which are two different measures of island size, and the gradients of these quantities with respect to any magnetic field parameter. (The residue and its gradient can be calculated for any periodic magnetic field line, even when it is not an O point/island center.) The only thing needed is a magnetic field function, along with first and second spatial derivatives in the poloidal plane, and the magnetic field gradient function, which calculates the gradient of the magnetic field and its first spatial derivative in the poloidal plane with respect to any of the magnetic field parameters.

# Outline of scripts and functions

## analyze.c
function for analyzing a magnetic configuration and its islands.

## optimize.c
function for optimizing a magnetic configuration and its islands. At the moment it is very basic and can handle only simple optimizations, thus it needs to be heavily updated or replaced for optimizations over more parameters.

## magfield.c 
several functions are included here:

### fetchparams(...): 
takes no arguments; returns a structure of type **fieldparams** containing all the  information necessary to evaluate the magnetic field. Currenly three magnetic field types are treated: **Reim, heli, coil** which stand for Reiman, helical, coils.
### BReim(...): 
takes 9 arguments, three of which specify the position at which the magnetic field is evaluated and the rest specify the parameters of the magnetic field of type  **Reim**; returns a structure of type **field** containing the magnetic field, its first and second derivatives in the poloidal plane.
### Bcoil(...): 
takes 6 arguments, 3 specify the position at which the magnetic field is evaluated and the remaining 3 specify the coils producing the magnetic field of type **coil**; returns a structure of type **field** containing the magnetic field, its first and second derivatives in the poloidal plane specified by the toroidal angle.
### **delta(...)**: 
takes 1 argument; returns 1.0 if the argument is the integer 0. It's not an entirely necessary function, the lines of code where it is used could be replaced by something which does not make use of this function (which I might do).
### **Bfield(...)**: 
takes 3 arguments, two specify the position at which the magnetic field is to be evaluated (one is a 2-vector), and the other one contains the structure of type **fieldparams** containing all the information necessary to evaluate the magnetic field; returns a structure of type **field** containing the magnetic field, its first and second derivatives in the poloidal plane specified by the toroidal angle. It calls the functions **BReim(...)** and **Bcoil(...)** if the magnetic field type is **Reim** or **coil** respectively. The evaluation of the magnetic field for type **heli** is carried out in this function directly, although this can (and I originally intended to) make this into a separate function as well to be called here.
### **gradBReim(...)**:
takes 9 arguments, three of which specify the position at which the magnetic field is evaluated and the rest specify the parameters of the magnetic field of type  **Reim**; returns a **pointer** to x structures of type **field** containing the gradients, with respect to the x parameters of the magnetic field, of the magnetic field and its first derivative in the poloidal plane.
### **shapeBcoil(...)**: 
takes 3 arguments, 2 specify the position at which the magnetic field is evaluated (one is a 2-vector) and the remaining one specifies the position coordinates of the coil segment with respect to which the shape gradient of the magnetic field is evaluated; returns a **pointer** to three structures of type **field** containing the shape gradient of the magnetic field at the given position with respect to the three coordinates of the given coil segment.
### **gradBheli(...)**:
takes 5 arguments, two specify the position at which the magnetic field is to be evaluated (one is a 2-vector), and the remaining 3 contains the magnetic field parameters; returns a \textbf{pointer} to x structures of type **field** containing the gradient of the magnetic field and its first poloidal derivative with respect to the $x$ parameters of the helical coil configuration.
### **gradBfield(...)**: 
takes 5 arguments, two specify the position at which the magnetic field is to be evaluated (one is a 2-vector), and the other three contain the magnetic field parameters; returns a **pointer** to x structures of type **field** containing the gradient of the magnetic field and its first poloidal derivative with respect to the x parameters of the specified magnetic field type. It calls the functions **gradBReim(...)** and **shapeBcoil(...)** and  **gradBheli(...)**  if the magnetic field type is **Reim** or **coil**  or **heli** respectively.
