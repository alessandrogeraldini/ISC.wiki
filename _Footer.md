The **Island Sensitivity Code (ISC)** calculates the island width and Residue, which are two different measures of island size, and the gradients of these quantities with respect to any magnetic field parameter. (The residue and its gradient can be calculated for any periodic magnetic field line, even when it is not an O point/island center.) The only thing needed is a magnetic field function, along with first and second spatial derivatives in the poloidal plane, and the magnetic field gradient function, which calculates the gradient of the magnetic field and its first spatial derivative in the poloidal plane with respect to any of the magnetic field parameters.

# Input files

For now there are only two input files:

## magfieldparams.txt
This contains the following information:

### magnetic field _type_
currently supported types are _Reim_, _heli_ or _coil_
### field _periods_
an integer corresponding to the number of field periods
### number of coils _ncoils_
for _coil_ and _heli_ type this is the number of coils, for _Reim_ this is 1
### number of "differentiable" parameters _ndiff_
the number of parameters _per coil segment_ with respect to which differentiation can be carried out (for _coil_ type this is currently 3, for the x, y, and z coordinates, although one could add a fourth one corresponding to current)
### integer parameters _consts_
any integer parameters of the magnetic field configuration: for type _coil_ this is a list of integer corresponding to the number of segments per coil
### double parameters _params_
any non-integer parameters which are fixed and not allowed to be differentiated with respect to
### list of differentiable parameters (no name)
up to 3 dimensional e.g. for coil type each line is x, y, z and current, a group of adjacent lines is a coil, and a space separates different coils

## fixedpoints.txt

Each line corresponds to a list of (R,Z) coordinates which are a good guess for the magnetic axis and the positions of some different fixed points. For the fixed points that are not the magnetic axis the poloidal and toroidal mode numbers (integers) are also included, so 4 numbers are given. 
(In the future this could be replaced by just the number L, or perhaps specifying these integers could be avoided by automatically searching for solutions with L = 12 (then checking if L=1,2,3,4 or 6), 11, 10, 9, 8, 7, 5 each time assuming that islands with L>12 are too small to be relevant)

# Outline of scripts and functions

## analyze.c
function for analyzing a magnetic configuration and its islands.

## optimize.c
function for optimizing a magnetic configuration and its islands. At the moment it is very basic and can handle only simple optimizations, thus it needs to be heavily updated or replaced for optimizations over more parameters.

## magfield.c 
several functions are included here:

### fetchparams(): 
takes no arguments; returns a structure of type **fieldparams** containing all the  information necessary to evaluate the magnetic field. Currenly three magnetic field types are treated: **Reim, heli, coil** which stand for Reiman, helical, coils.
### BReim(): 
takes 9 arguments, three of which specify the position at which the magnetic field is evaluated and the rest specify the parameters of the magnetic field of type  **Reim**; returns a structure of type **field** containing the magnetic field, its first and second derivatives in the poloidal plane.
### Bcoil(): 
takes 6 arguments, 3 specify the position at which the magnetic field is evaluated and the remaining 3 specify the coils producing the magnetic field of type **coil**; returns a structure of type **field** containing the magnetic field, its first and second derivatives in the poloidal plane specified by the toroidal angle.
### **delta()**: 
takes 1 argument; returns 1.0 if the argument is the integer 0. It's not an entirely necessary function, the lines of code where it is used could be replaced by something which does not make use of this function (which I might do).
### **Bfield()**: 
takes 3 arguments, two specify the position at which the magnetic field is to be evaluated (one is a 2-vector), and the other one contains the structure of type **fieldparams** containing all the information necessary to evaluate the magnetic field; returns a structure of type **field** containing the magnetic field, its first and second derivatives in the poloidal plane specified by the toroidal angle. It calls the functions **BReim()** and **Bcoil(...)** if the magnetic field type is **Reim** or **coil** respectively. The evaluation of the magnetic field for type **heli** is carried out in this function directly, although this can (and I originally intended to) make this into a separate function as well to be called here.
### **gradBReim()**:
takes 9 arguments, three of which specify the position at which the magnetic field is evaluated and the rest specify the parameters of the magnetic field of type  **Reim**; returns a **pointer** to x structures of type **field** containing the gradients, with respect to the x parameters of the magnetic field, of the magnetic field and its first derivative in the poloidal plane.
### **shapeBcoil()**: 
takes 3 arguments, 2 specify the position at which the magnetic field is evaluated (one is a 2-vector) and the remaining one specifies the position coordinates of the coil segment with respect to which the shape gradient of the magnetic field is evaluated; returns a **pointer** to three structures of type **field** containing the shape gradient of the magnetic field at the given position with respect to the three coordinates of the given coil segment.
### **gradBheli()**:
takes 5 arguments, two specify the position at which the magnetic field is to be evaluated (one is a 2-vector), and the remaining 3 contains the magnetic field parameters; returns a *pointer* to x structures of type **field** containing the gradient of the magnetic field and its first poloidal derivative with respect to the x parameters of the helical coil configuration.
### **gradBfield()**: 
takes 5 arguments, two specify the position at which the magnetic field is to be evaluated (one is a 2-vector), and the other three contain the magnetic field parameters; returns a **pointer** to x structures of type **field** containing the gradient of the magnetic field and its first poloidal derivative with respect to the x parameters of the specified magnetic field type. It calls the functions **gradBReim()** and **shapeBcoil()** and  **gradBheli()**  if the magnetic field type is **Reim** or **coil**  or **heli** respectively.

## linetodata.c:
linetodata() takes two arguments, a string containing the line of a file, and a pointer to an integer; returns a **pointer** to an array of **doubles**, obtained from the string.

## findcentre.c: 
contains several functions used to solve for periodic magnetic field lines, tangent maps and adjoint variables:

### rho(): 
takes 3 arguments including the fixed point index; returns an **integer** corresponding to the reordered fixed point index.
### inverserho(): 
takes 3 arguments including the reordered fixed point index; returns an **integer** corresponding to the fixed point index.

### printstructposition()}: 
takes 2 arguments including a string and the structure of type position; void function that prints the name of the structure and its elements.
### printstructfield(): 
takes 2 arguments including a string and the structure of type field; void function that prints the name of the structure and its elements.
### solve_magneticaxis(): 
takes 5 arguments including field parameters and island center guess; returns the structure type position containing the magnetic axis. _This function has become redundant and may be eliminated_.
### solve_magneticaxis_save(): 
takes 6 arguments including field parameters and island center guess; **void** function which stores the magnetic axis position and tangent map in a pointer to structures of type position, and the magnetic field and its first and second poloidal derivatives on the magnetic axis in a pointer to structures of type field.

### extsolve_periodicfieldline(): 
takes 12 arguments including field parameters and a guess for the periodic field line position; returns an **integer** which is 0 if the periodic field line has been found successfully and 1 otherwise, and assigns several values, containing information about the periodic magnetic field line and the associated island chain, to pointers that are passed to this function. The pointer to structures of type **ext_position** contains all the information about the periodic field line (positions, tangent maps, residue, width) at each iterate.

### solve_lambda_circ(): 
takes 4 arguments including the structure of type **ext_position**; returns a structure of type **position** containing the initial value of the adjoint variable corresponding to the circumference (sum of chords).
### solve_mu_tangent(): 
takes 5 arguments including the structure of type **ext_position**; returns a pointer to pointers to structures of type *position* containing the values of the adjoint variable μ of the quantity Σ (related to the tangent map) corresponding to the kth iterate (out of L) and the Qth turn around the periodic field line (out of Q_0); returns 
### solve_lambda_tangent(): 
takes 7 arguments including the structure of type **ext_position** and the structure of type **position** containing the adjoint variable of the circumference; returns a pointer to pointers to structures of type position containing the values of the adjoint variable **λ**_k,Q of the quantity Σ (related to the tangent map) corresponding to the kth iterate (out of L) and the Qth turn around the periodic field line (out of Q_0).
### solve_lambda_Res(): 
takes 6 arguments including the structure of type **position** and the structure of type **position** containing the adjoint variable of the circumference; **void** function that fills a pointer to pointers to structures of type position containing the values of the adjoint variable λ_R of the residue of the fixed point.
### solve_lambdaXp(): 
takes 6 arguments
### solve_gradXp(): 
takes 9 arguments; **void** function that fills a **pointer** to 2 **doubles** corresponding to the gradient of the fixed point position.
### solve_gradcirc(): 
takes 9 arguments; **void** function that fills a **pointer** to a **double** corresponding to the gradient of the circumference (sum of chords).
### solve_gradtangent(): 
takes 11 arguments; **void** function that fills a **pointer to pointers** to **doubles** corresponding to the gradient of Σ (quantity related to tangent map.
### solve_gradRes(): 
takes 9 arguments; **void** function that fills a **pointer** to a **double** corresponding to the gradient of the residue. 

## RungeKutta.c: 
contains functions that perform a Runge Kutta step forward in the equations of findcentre.c:

### addstructs(): 
takes 4 arguments, two structures of type position and two doubles; returns a **{structure** of type **position** containing the sum of the structures weighted by the two numbers.
### addstructsreassign(): 
takes 5 arguments, two structures of type position and two doubles; **void** function which changes one of the arguments (which one is specified by the 5th argument) to the sum of the structures weighted by the two numbers in the argument.
### derivative_center(): 
takes 2 arguments, the magnetic field value and position; returns a **structure** of type **position** containing the right hand side of the equation of motion of the periodic field line position and tangent map.
### derivative\_center(): 
takes 3 arguments, the magnetic field value and position, and the displacement vector **s**_perp from the periodic field line; returns a **structure** of type **position** containing the right hand side of the equation of motion of the displacement from the periodic field line position.
### derivative\_lambdacirc\_mutangent(): 
takes 3 arguments, the magnetic field value and position, and either the adjoint variable **λ**_C or the adjoint variable **μ**_Σ from the periodic field line; returns a **structure** of type **position** containing the right hand side of the equation of motion of the displacement from the periodic field line position.
### derivative_lambdatangent(): 
takes 5 arguments, the magnetic field value and position, the adjoint variable **λ**_Σ, the adjoint variable **μ**_Σ and **s**_perp; returns a **structure** of type **position** containing the right hand side of the equation of motion of the adjoint equation of **λ**_Σ.
### derivative_lambdamu(): 
takes 3 arguments, the magnetic field value and position, the adjoint variable **λ**_Σ, the adjoint variable **μ**_Σ and **s**_perp; returns a **structure** of type **position** containing the right hand side of the equation of motion of the adjoint equation of **λ**_Σ.
### derivative_gradcirc(): 
takes 5 arguments, the magnetic field value/derivatives and position/tangent map, the gradient of the magnetic field value/derivative, the adjoint variable λ_C and the number x of parameters with respect to which the gradient is taken; returns a **pointer** to x **doubles** containing the right hand side of the equation for the gradient of the circumference with respect to the x parameters.
### derivative_gradXp(): 
takes 5 arguments, the magnetic field value/derivatives and position/tangent map, the gradient of the magnetic field value/derivative, the adjoint variable λ_C and the number x of parameters with respect to which the gradient is taken; returns a **pointer** to x **doubles** containing the right hand side of the equation for the gradient of the circumference with respect to the x parameters.
### derivative_gradtangent(): 
takes 7 arguments, the magnetic field value/derivatives and position/tangent map, the gradient of the magnetic field value/derivative, the adjoint variable **λ**_C and the number x of parameters with respect to which the gradient is taken; returns a **pointer** to x **doubles** containing the right hand side of the equation for the gradient of the circumference with respect to the x parameters.
### derivative_gradRes(): 
takes 5 arguments, the magnetic field value/derivatives and position/tangent map, the gradient of the magnetic field value/derivative, the adjoint variable **λ**_C and the number x of parameters with respect to which the gradient is taken; returns a **pointe** to x **doubles** containing the right hand side of the equation for the gradient of the circumference with respect to the x parameters.
### RK4step(): 
takes 5 arguments; **void** function which updates the position and tangent map along a field line.
### RK4stepsave(): 
takes 6 arguments; same as above but saves the position and tangent map, as well as the field values and derivatives, along the periodic magnetic field.
### RK4step_withsavedB(): 
takes 4 arguments.
### RK4step_lambdacirc\_mutangent(): 
takes 5 arguments.
### RK4step_lambdatangent(\ldots): 
takes 7 arguments.
### RK4step_lambdaRes(): 
takes 6 arguments.
### RK4step_gradcirc(): 
takes 6 arguments.
### RK4step_gradRes(): 
takes 9 arguments.
### RK4step_gradXp(): 
takes 9 arguments.

## iota\_Poincare.c: 
contains **iotaprofile()** function that calculates the iota profile and the Poincaré plot.

## linalg2x2.c: 
contains functions that perform a Runge Kutta step forward in the equations of findcentre.c:

### printmat(): 
takes 4 arguments; **void** function printing a matrix. 
### linalg2x2(\ldots): 
takes 5 arguments; **void** function that calculates the determinant, trace, eigenvalues and eigenvectors.
### set\_identity(): 
takes no arguments; function returning a **pointer to pointers** to two **doubles** which is the identity matrix.
### set\_zeros(): 
takes no arguments; function returning a **pointer to pointers** to two **doubles** which is the zero matrix.
### invert2x2(): 
takes 2 arguments; function returning a **pointer to pointers** to two **doubles** which is the inverse of the matrix in the argument.
### adj2x2(): 
takes 2 argument; function returning a **pointer to pointers** to two **doubles** which is the adjoint of the matrix in the argument.
### multiply2x2(): 
takes 3 arguments; returns a **pointer to pointers** to two **doubles** which is the product of two matrices in the arguments.
### multiply2x2reassign(): 
takes 3 arguments; **void** function which assigns to one of the arguments a **pointer to pointers** to two **doubles** which is the product of two matrices in the arguments.
### multiply(): 
takes 2 arguments; returns a **pointer** to two **doubles** which is the product of the matrix and the vector in the arguments.
### symmeigs(): 
takes 4 arguments; **void** function that calculates the symmetrized eigenvectors and eigenvalues of the matrix in the argument.
### inner(): 
takes 3 arguments; returns a **double** which is the inner product **v**_1 \cdot M **v**_2 of the 2 vectors **v**_1 and **v**_2 and the matrix M.

## magfield_Dommaschk.c: 
contains functions that compute the magnetic field from Dommaschk potential. This script is currently redundant, although the equations contained within are correct.
