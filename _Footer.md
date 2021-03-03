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

### linetodata.c:
\textbf{linetodata(\dots)} takes two arguments, a string containing the line of a file, and a pointer to an integer; returns a \textbf{pointer} to an array of \textbf{doubles}, obtained from the string.
### \textbf{findcentre.c}: 
contains several functions used to solve for periodic magnetic field lines, tangent maps and adjoint variables:
\begin{itemize}
### \textbf{rho(\ldots)}: 
takes 3 arguments including the fixed point index; returns an \textbf{integer} corresponding to the reordered fixed point index.
### \textbf{inverserho(\ldots)}: 
takes 3 arguments including the reordered fixed point index; returns an \textbf{integer} corresponding to the fixed point index.
### \textbf{printstructposition(\ldots)}: 
takes 2 arguments including a string and the structure of type position; void function that prints the name of the structure and its elements.
### \textbf{printstructfield(\ldots)}: 
takes 2 arguments including a string and the structure of type field; void function that prints the name of the structure and its elements.
### \textbf{solve\_magneticaxis(\ldots)}: 
takes 5 arguments including field parameters and island center guess; returns the structure type position containing the magnetic axis. \textit{This function has become redundant and may be eliminated}.
### \textbf{solve\_magneticaxis\_save(\ldots)}: 
takes 6 arguments including field parameters and island center guess; \textbf{void} function which stores the magnetic axis position and tangent map in a pointer to structures of type position, and the magnetic field and its first and second poloidal derivatives on the magnetic axis in a pointer to structures of type field.
### \textbf{extsolve\_periodicfieldline(\dots)}: 
takes 12 arguments including field parameters and a guess for the periodic field line position; returns an \textbf{integer} which is 0 if the periodic field line has been found successfully and 1 otherwise, and assigns several values, containing information about the periodic magnetic field line and the associated island chain, to pointers that are passed to this function. The pointer to structures of type \textbf{ext\_position} contains all the information about the periodic field line (positions, tangent maps, residue, width) at each iterate.
### \textbf{solve\_lambda\_circ(\ldots)}: 
takes 4 arguments including the structure of type \textbf{ext\_position}; returns a structure of type \textbf{position} containing the initial value of the adjoint variable corresponding to the circumference (sum of chords).
\item \textbf{solve\_mu\_tangent(\ldots)}: takes 5 arguments including the structure of type \textbf{ext\_position}; returns a pointer to pointers to structures of type \textbf{position} containing the values of the adjoint variable $\boldsymbol{\mu}$ of the quantity $\Sigma$ (related to the tangent map) corresponding to the $k$th iterate (out of $L$) and the $Q$th turn around the periodic field line (out of $Q_0$); returns 
### textbf{solve\_lambda\_tangent(\ldots)}: 
takes 7 arguments including the structure of type \textbf{ext\_position} and the structure of type \textbf{position} containing the adjoint variable of the circumference; returns a pointer to pointers to structures of type position containing the values of the adjoint variable $\boldsymbol{\lambda}_{k,Q}$ of the quantity $\Sigma$ (related to the tangent map) corresponding to the $k$th iterate (out of $L$) and the $Q$th turn around the periodic field line (out of $Q_0$).
### \textbf{solve\_lambda\_Res(\ldots)}: 
takes 6 arguments including the structure of type \textbf{position} and the structure of type \textbf{position} containing the adjoint variable of the circumference; \textbf{void} function that fills a pointer to pointers to structures of type position containing the values of the adjoint variable $\boldsymbol{\lambda}_{\mathcal{R}}$ of the residue of the fixed point.
### solve_lambdaXp(...): 
takes 6 arguments
### solve_gradXp(...): 
takes 9 arguments; \textbf{void} function that fills a \textbf{pointer} to 2 \textbf{doubles} corresponding to the gradient of the fixed point position.
### solve_gradcirc(...): 
takes 9 arguments; \textbf{void} function that fills a \textbf{pointer} to a \textbf{double} corresponding to the gradient of the circumference (sum of chords).
### \textbf{solve\_gradtangent(\ldots)}: 
takes 11 arguments; \textbf{void} function that fills a \textbf{pointer} to pointers to \textbf{doubles} corresponding to the gradient of $\Sigma$ (quantity related to tangent map.
### \textbf{solve\_gradRes(\ldots)}: 
takes 9 arguments; \textbf{void} function that fills a \textbf{pointer} to a \textbf{double} corresponding to the gradient of the residue $\mathcal R$. 
\end{itemize}
