# PS6 reference responses

Model answers to the two written questions. The numbers come from the reference
outputs; every correct solution gives the same numbers.

1. **Why do Y and Z stay on after the signal is gone?** In `memory.csv`, give
   protein Y at 120 min (the end of the 60-min pulse) and at 900 min, in the
   memory motif (`pY_nmol_per_gDW`) and in the circuit with the Y–Z loop cut
   (`pY_no_loop_nmol_per_gDW`). Then use the promoter states of genes Y and Z in
   `data/memory.toml` to explain why Y and Z stay on in the memory motif but not
   when the loop is cut.

   At the end of the pulse (120 min), the concentration of protein Y is 141.0
   nmol/gDW in the memory motif and 94.2 nmol/gDW in the circuit with the Y–Z
   loop cut. At 900 min, the concentration of protein Y is 1900.5 nmol/gDW in
   the memory motif, the high steady state, and 11.1 nmol/gDW in the circuit
   with the loop cut.

   During the pulse, part of protein X is bound to the inducer and binds the
   promoters of genes Y and Z, so the concentrations of proteins Y and Z rise in
   both circuits. After the pulse, no protein X is bound to the inducer, so the
   states with protein X bound add nothing to the control variables of genes Y
   and Z.

   In the memory motif, the promoter of gene Y has a state with protein Z bound,
   and the promoter of gene Z has a state with protein Y bound. Each of these
   states has `dG` = −5.94 kJ/mol, so its `W` is about 10. In the control
   variable, this `W` is multiplied by the bound fraction of the protein bound
   in the state, which rises with the concentration of that protein (`K` = 600
   nmol/gDW, `n` = 3). At the low steady state (11.2 nmol/gDW), the bound
   fraction is almost 0, and the control variable of gene Y is 0.005. At the end
   of the pulse (141.0 nmol/gDW), the control variable of gene Y is 0.12, with no
   inducer. At this control variable, proteins Y and Z are made faster than
   degradation and dilution remove them, so proteins Y and Z keep rising, which
   raises the control variables of genes Y and Z further. Proteins Y and Z rise
   to the high steady state, where the control variables of genes Y and Z are
   0.91, and stay there.

   With the loop cut, the states with protein Y or protein Z bound are left out.
   After the pulse, only the state with RNA polymerase bound alone (the leak,
   `dG` = 13.66 kJ/mol, `W` about 0.005) adds to the control variables of genes
   Y and Z. The control variables of genes Y and Z fall to 0.005, and
   degradation and dilution bring protein Y back down to 11.1 nmol/gDW.

2. **How long must the signal last?** In `pulse-threshold.csv`, give the
   shortest remembered pulse at each inducer concentration. Then explain why a
   weaker signal must last longer.

   The shortest remembered pulse is 190 min at 2 µM, 40 min at 5 µM, 26 min at
   10 µM, 22 min at 20 µM, and 20 min at 50 µM.

   A pulse is remembered when the mRNA and protein of genes Y and Z made during
   the pulse carry protein Y past the middle steady state (95.2 nmol/gDW in
   `steady-states.csv`). Above the middle state, the Y–Z loop carries proteins Y
   and Z to the high state. Below the middle state, degradation and dilution
   bring proteins Y and Z back to the low state.

   Only protein X that is bound to the inducer can bind the promoters of genes Y
   and Z. With `K_I` = 10 µM and `n_I` = 1, the fraction of protein X bound to
   the inducer is 1/6 at 2 µM, 1/3 at 5 µM, 1/2 at 10 µM, 2/3 at 20 µM, and 5/6
   at 50 µM. A weaker signal, a lower inducer concentration, leaves less of
   protein X bound to the inducer. The states with protein X bound then add less
   to the control variables of genes Y and Z, so proteins Y and Z rise more
   slowly during the pulse, and the pulse must last longer to carry protein Y
   past the middle state.
