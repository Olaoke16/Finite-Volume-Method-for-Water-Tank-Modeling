Domestic electric water heaters store sensible thermal energy in a vertical cylindrical tank. 
Their useful capacity and recovery behavior are strongly controlled by thermal stratification: warm, low-density water tends to remain near the outlet at the top, while colder, denser inlet water remains near the bottom. 
Good stratification delays the delivery of cold water to the outlet, improves the useful hot-water draw volume, and reduces unnecessary mixing.  
The computational domain in this work is the axisymmetric half-section of a cylindrical water-heater tank. 
The radial coordinate r extends from the centerline to the inner tank wall, and the axial coordinate z extends from the bottom to the top of the water volume. 
The model includes lower and upper electric heating elements, inlet and outlet ports, and three thermistor/sensor locations along the wall. 
The full tank is represented by rotating the two-dimensional r-z plane about the centerline, which reduces the computational cost while preserving the dominant vertical stratification physics.
The computational domain is divided into Nr × Nz uniform control volumes (CVs). 
Each CV centered at node (i, j) spans radial width Δr and axial height Δz. 
In the finite volume method (FVM), the energy equation is integrated over each control volume, and the divergence terms are transformed into surface fluxes using the divergence theorem. 
This ensures that heat transport is treated in a conservative form, where the net flux entering and leaving each control volume is directly balanced with transient storage and internal heat generation. 
The FVM formulation solves the conservation equations for mass, momentum, and energy to obtain the transient temperature distribution inside the tank. 
The velocity field is obtained from the momentum equations, while mass conservation is enforced through pressure correction using the SIMPLE algorithm. 
The corrected velocity field is then used in the energy equation to compute the temperature profile during the soak, draw, and recovery periods.
Attached Figures show the result for the soak period .......

<img width="1020" height="829" alt="image" src="https://github.com/user-attachments/assets/c5ae8bd4-1a6e-405e-812c-269ac732ed64" />
<img width="866" height="463" alt="image" src="https://github.com/user-attachments/assets/4b06e054-3a94-4e9d-8b64-9f05c563b9c0" />
<img width="844" height="381" alt="image" src="https://github.com/user-attachments/assets/5e2dcf25-f75d-4b80-ab25-552283a970e0" />
