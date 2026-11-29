.. list-table::
   :header-rows: 1
   :widths: 28 13 9 9 9 32

   * - Option
     - added to
     - 1 rank
     - 4 ranks
     - added time
     - notes
   * - base
     -
     - 100 (0.88 s)
     - 100 (0.34 s)
     -
     - mostly the marine deposition and the flow accumulation
   * - **Erosion and hillslope laws**
     -
     -
     -
     -
     -
   * - non-linear SPL
     - base
     - 58
     - 60
     - 0
     - changes the relief: the marine step does less work here
   * - transport-limited SPL
     - base
     - 145
     - 156
     - 52
     - 
   * - non-linear hillslope
     - base
     - 95
     - 100
     - 1
     - 
   * - soil
     - base
     - 122
     - 121
     - 21
     - soil-aware SPL and soil diffusion (SNES, TS)
   * - **Climate, ice and the lithosphere**
     -
     -
     -
     -
     -
   * - flexure
     - base
     - 98
     - 102
     - 1
     - operator factorised once
   * - orography
     - base
     - 59
     - 59
     - 3
     - lowers the rain here: less flow and marine work
   * - ice
     - base
     - 102
     - 105
     - 8
     - 
   * - **Stratigraphy**
     -
     -
     -
     -
     -
   * - stratigraphy
     - base
     - 106
     - 107
     - 4
     - memory grows with the layers (below)
   * - dual lithology
     - stratigraphy
     - 111
     - 116
     - 5
     - a second (mud) routing in the cascades
   * - provenance (3 classes)
     - dual lithology
     - 198
     - 179
     - 58
     - one routed column per class
   * - **Groundwater and geochemistry**
     -
     -
     -
     -
     -
   * - groundwater
     - base
     - 140
     - 157
     - 57
     - AMG head solve
   * - + duricrust
     - groundwater
     - 142
     - 155
     - 0
     - 
   * - + geochemistry
     - duricrust
     - 170
     - 182
     - 38
     - one direct (MUMPS) solve per species
   * - **Marine processes**
     -
     -
     -
     -
     -
   * - gravity currents
     - dual lithology
     - 126
     - 128
     - 13
     - its own network and solve, inside the marine step
   * - pelagic rain
     - dual lithology
     - 198
     - 185
     - 65
     - clay decay solve, and carb_mud added to the marine routing
   * - carbonates
     - dual lithology
     - 221
     - 216
     - 91
     - three more lithologies in the marine routing
   * - + exposure
     - carbonates
     - 223
     - 216
     - 4
     - one screened-Poisson solve
   * - + turbidity
     - carbonates
     - 245
     - 225
     - 10
     - 
   * - + waves
     - carbonates
     - 228
     - 214
     - 3
     - one upwind solve per wave direction
   * - + coastal erosion
     - carbonates
     - 232
     - 223
     - 0
     - 
   * - + karst
     - carbonates
     - 244
     - 224
     - 2
     - 
