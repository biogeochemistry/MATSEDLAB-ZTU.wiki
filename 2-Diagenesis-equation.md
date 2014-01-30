The general, one-dimensional (1D) continuum representation of coupled mass transport and biogeochemical reactions in aquatic sediments is expressed by a set of PDEs of the form (Aguilera et al., 2005):

∂(εC_i )/∂t=[∂/∂x (Dε ∂(C_i )/∂x)-∂/∂x (ϑεC_i )]+ε∑〖r(x,t,〗 C_i,…) 	i=1,2,..,L 	 	(1)

where Ci is the concentration of constituent i (solid-bound and solute concentrations are expressed in mass per g solid and mass per L pore water, respectively), x is the position along the 1-D vertical domain, with x = 0 corresponding to the sediment-water interface (SWI), and t denotes time. In Eq. (1), ∑〖r(x,t,〗 C_i,…) is the sum of the sources and sinks of species i; it includes the rates of all the (bio)geochemical reactions producing or consuming species i, as well as the non-local transport processes that add or remove the dissolved species, most notably through the irrigation of macrofaunal burrows. In a multicomponent reaction network, the various chemical species are coupled to one another via the reaction rate expressions appearing in ∑▒〖r(x,t,〗 C_i,…). The variables ε, D and v have different meanings depending on whether the given constituent is solid-bound or dissolved (Table 1). Advection in early diagenetic models corresponds to the bulk displacement of solids or pore water, relative to the adopted reference frame, that is, the SWI: x = 0. If there is negligible compaction or externally impressed flow, advection of the pore water equals the burial rate of the solids (Berner, 1964). Examples of environments with externally impressed pore water flow include active submarine seeps and sediments in groundwater-fed lakes. 

The initial distribution of all the species as a function of depth can be defined as follows:

C_i (x,0)=I_i (x) 									 (2)

For solute species, the upper boundary condition at x = 0 is the bottom water concentration:

C_i (0,t)=B_i (t) 									 (3)

For solid-bound species, the flux continuity condition is used at x = 0:

D_b  (∂C_i)⁄∂x-wC_i=J_i (t)/F_con							 (4)

where Ji(t) is the (time-dependent) depositional flux of the given solid-bound species, while w and D_b  are the sedimentation rate and bioturbation coefficient, respectively. The conversion factor, Fcon, ensures consistency among the units of J, C, w and D_b. In the scripts provided with this manuscript the units used are µmol cm-2 yr-1 (J), µmol g-1 (C) for solid species, cm yr-1 (w) and cm2 yr-1 (D_b); Fcon then equals (1 – )/, where  is the dry sediment density (g cm-3) and  the sediment porosity. At the lower boundary condition, zero gradients are imposed for all solute and solid-bound species:

  (∂C_i (x_L,t))⁄∂x=0 		
