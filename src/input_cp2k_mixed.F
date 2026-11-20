!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief builds the input structure for the MIXED environment
!> \par History
!>      10.2008 created [tlaino]
!> \author Teodoro Laino [tlaino] - University of Zurich
! **************************************************************************************************
MODULE input_cp2k_mixed
   USE bibliography,                    ONLY: Holmberg2017,&
                                              Holmberg2018,&
                                              Mavros2015,&
                                              Migliore2009
   USE cp_output_handling,              ONLY: add_last_numeric,&
                                              cp_print_key_section_create,&
                                              low_print_level,&
                                              medium_print_level
   USE input_constants,                 ONLY: mix_cdft,&
                                              mix_coupled,&
                                              mix_generic,&
                                              mix_linear_combination,&
                                              mix_minimum,&
                                              mix_restrained, &
                                              mix_adiab !FI - CHANGE
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: char_t,&
                                              integer_t,&
                                              lchar_t,&
                                              logical_t,&
                                              real_t
   USE kinds,                           ONLY: dp
   USE string_utilities,                ONLY: s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_mixed'

   PUBLIC :: create_mix_section

CONTAINS

! **************************************************************************************************
!> \brief Create the input section for MIXED.
!> \param section the section to create
!> \author fschiff
! **************************************************************************************************
   SUBROUTINE create_mix_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: sub2section, sub3section, subsection
      !FI - CHANGE
      TYPE(section_type), POINTER              :: print_key
      !FI - END CHANGE

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="MIXED", &
                          description="This section contains all information to run with a hamiltonian "// &
                          "defined by a mixing of force_evals", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)
      NULLIFY (keyword, subsection)

      CALL keyword_create( &
         keyword, __LOCATION__, name="MIXING_TYPE", &
         description="The type of mixing to be employed", &
         usage="MIXING_TYPE LINEAR_COMBINATION", &
         default_i_val=mix_linear_combination, &
         enum_c_vals=s2a("LINEAR_COMBINATION", &
                         "MINIMUM", &
                         "COUPLED", &
                         "RESTRAINT", &
                         "GENMIX", &
                         "MIXED_CDFT", &
                         "ADIABATIC"), & !FI - CHANGE
         enum_desc=s2a("Linear combination of force envs (support only 2 force_evals)", &
                       "Use the force env with the minimum energy (support only 2 force_evals)", &
                       "Consider the force envs as a two state system with a given"// &
                       " coupling matrix element (support only 2 force_evals)", &
                       "Use the difference between the energy of the force envs as a"// &
                       " restraint on the first (support only 2 force_evals)", &
                       "Defines a user-driven generica coupling (support for an unlimited number of force_eval)", &
                       "Consider each force env as a CDFT state (supports an unlimited number of force_eval "// &
                       "for calculation of CDFT properties, but only two states can be mixed for forces).", &
                       "Combines the diabatic forces to get the adiabatic forces (unlimited No. of force_eval)"), &
                       !FI - CHANGE
         enum_i_vals=[mix_linear_combination, mix_minimum, mix_coupled, mix_restrained, mix_generic, &
                      mix_cdft, mix_adiab]) !FI - CHANGE
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GROUP_PARTITION", &
                          description="gives the exact number of processors for each group."// &
                          " If not specified processors allocated will be equally distributed for"// &
                          " the specified subforce_eval, trying to build a number of groups equal to the"// &
                          " number of subforce_eval specified.", &
                          usage="group_partition  2 2 4 2 4 ", type_of_var=integer_t, n_var=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NGROUPS", variants=["NGROUP"], &
                          description="Gives the wanted number of groups. If not specified the number"// &
                          " of groups is set to the number of subforce_eval defined.", &
                          usage="ngroups 4", type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Double force_eval
      CALL section_create(subsection, __LOCATION__, name="LINEAR", &
                          description="Linear combination between two force_eval:  F= lambda F1 + (1-lambda) F2", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="LAMBDA", &
                          description="Specify the mixing parameter lambda in the formula.", &
                          usage="lambda <REAL>", type_of_var=real_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)
      ! Mixed CDFT section
      CALL section_create(subsection, __LOCATION__, name="MIXED_CDFT", &
                          description="Calculate properties involving multiple constrained states. "// &
                          "Each repetition of the FORCE_EVAL section defines a new CDFT state that is "// &
                          "included in the simulation. The DFT&QS&CDFT section must be active in each "// &
                          "FORCE_EVAL and it must be consistently defined. When the keyword "// &
                          "MIXED&NGROUPS is set to a value 2 or larger, the CDFT states are solved in "// &
                          "parallel, whereas when it is set to 1, the states are solved in serial. "// &
                          "During MD, the system can be translated using only two of the CDFT states, "// &
                          "which are selected with the keyword FORCE_STATES. The forces are determined "// &
                          "by the linear combination F= lambda F1 + (1-lambda) F2.", &
                          n_keywords=11, n_subsections=2, repeats=.FALSE., citations=[Holmberg2017, Holmberg2018])

      CALL keyword_create(keyword, __LOCATION__, name="LAMBDA", &
                          description="Specify the mixing parameter lambda in the formula.", &
                          usage="lambda <REAL>", type_of_var=real_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FORCE_STATES", &
                          description="Defines the CDFT states used to translate the system. ", &
                          usage="FORCE_STATES 1 1", n_var=2, &
                          default_i_vals=[1, 2], type_of_var=integer_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COUPLING", &
                          description="Parameter determining how often the CDFT electronic coupling element "// &
                          "is calculated. Use a negative number to disable and 0 means every step. By default, "// &
                          "the coupling is calculated by rotating the CDFT states to eigenstates of the weight "// &
                          "function matrix when a single constraint is active and the constraint definitions are "// &
                          "identical in both CDFT states. Otherwise uses Lowdin orthogonalization. For more than "// &
                          "two CDFT states, the couplings are not computed pairwise and the values might "// &
                          "deviate from values computed separately for each unique CDFT state pair.", &
                          usage="COUPLING <INT>", &
                          default_i_val=-1, &
                          type_of_var=integer_t, n_var=1)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PARALLEL_BUILD", &
                          description="Build CDFT weight function and gradients in parallel on all "// &
                          "N MPI processors before starting the CDFT SCF calculations of the 2 "// &
                          "involved CDFT states in parallel on N/2 processors. Supports only Becke "// &
                          "constraints that are identical in both states. Limited to 1 "// &
                          "charge constraint per state (different target values). "// &
                          "The keyword MIXED&NGROUPS must be set to 2.", &
                          usage="PARALLEL_BUILD TRUE", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DLB", &
                          description="Controls the activation of dynamic load balancing during a mixed CDFT calculation."// &
                          " Requires Gaussian cavity confinement. Works only in conjunction with keyword PARALLEL_BUILD.", &
                          usage="DLB", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="METRIC", variants=["COUPLING_METRIC"], &
                          description="Compute reliability metric for the CDFT electronic coupling element by "// &
                          "diagonalizing the difference density matrix.", &
                          usage="METRIC", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE., &
                          citations=[Mavros2015])
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WFN_OVERLAP", &
                          description="Compute the CDFT electronic coupling element using the wavefunction overlap "// &
                          "method in addition to the standard method defined by the keyword COUPLING. "// &
                          "In this method, the unconstrained KS ground state wavefunction (WFN_RESTART_FILE_NAME) "// &
                          "is represented as a linear combination of the CDFT states. For more than two CDFT states, "// &
                          "the coupling is computed pairwise for every state pair (contrary to other coupling methods).", &
                          usage="WFN_OVERLAP", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE., &
                          citations=[Migliore2009])
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LOWDIN", &
                          description="Compute the CDFT electronic coupling element using Lowdin orthogonalization. "// &
                          "This is the default behavior with multiple constraints and nonidentical constraints. "// &
                          "By activating this keyword, this method is also used to compute the coupling "// &
                          "when a single constraint is active in addition to the standard method.", &
                          usage="LOWDIN", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CI", variants=["CONFIGURATION_INTERACTION"], &
                          description="Perform a CDFT configuration interaction calculation (CDFT-CI). "// &
                          "The CI vector is expanded in the basis of the CDFT states. Diagonalizes the "// &
                          "nonorthogonal diabatic CDFT Hamiltonian. The energies and expansion coefficients "// &
                          "of the CDFT-CI states are outputted. Keyword COUPLING must be active "// &
                          "to use this feature.", &
                          usage="CI", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NONORTHOGONAL_COUPLING", &
                          variants=["NONORTHO_COUPLING"], &
                          description="Print out the nonorthogonal diabatic CDFT coupling between states, "// &
                          "as it appears in the mixed CDFT Hamiltonian before orthogonalization (coupling "// &
                          "calculations) and CDFT-CI. Useful for (re)constructing the Hamiltonian for additional "// &
                          "analysis. This is the CDFT interaction energy between states.", &
                          usage="NONORTHOGONAL_COUPLING", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_WITH_OCCUPATION_NUMBERS", &
                          description="Scale molecular orbitals with occupation numbers before calculating "// &
                          "the electronic coupling. Affects only simulations which employ MO smearing. "// &
                          "Disabling this keyword in conjunction with a properly selected EPS_OCCUPIED "// &
                          "threshold might be useful in systems with a large number of fractionally "// &
                          "occupied orbitals.", &
                          usage="SCALE_WITH_OCCUPATION_NUMBERS FALSE", type_of_var=logical_t, &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WFN_RESTART_FILE_NAME", &
                          description="Name of the wavefunction restart file that defines the unconstrained"// &
                          " KS ground state, which is used to compute the electronic coupling with"// &
                          " the wavefunction overlap method. May include a path.", &
                          usage="WFN_RESTART_FILE_NAME <FILENAME>", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_SVD", &
                          description="Determines the matrix inversion solver needed to compute the coupling."// &
                          " Default value implies LU decomposition, while values between 0.0 and 1.0"// &
                          " imply SVD decomposition. For SVD, the value acts as a threshold"// &
                          " for screening singular values so that only values above it are included"// &
                          " in the matrix pseudoinverse.", &
                          usage="EPS_SVD <REAL>", type_of_var=real_t, &
                          default_r_val=0.0_dp, repeats=.FALSE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_OCCUPIED", &
                          description="Threshold for determining which molecular orbitals are considered occupied"// &
                          " when fractional and/or empty orbitals are employed. Can and usually should be less than"// &
                          " the threshold EPS_FERMI_DIRAC defined in section SCF&SMEAR. Note that the number occupied"// &
                          " MOs should be constant in each CDFT state, since the CDFT coupling is only defined between"// &
                          " states in the same spin state. Fractionally occupied MOs might exhibit linear dependencies"// &
                          " and a singular value decomposition (EPS_SVD) can be used for removing these.", &
                          usage="EPS_OCCUPIED <REAL>", type_of_var=real_t, &
                          default_r_val=1.0E-6_dp, repeats=.FALSE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LOAD_SCALE", &
                          description="Control parameter for dynamic load balancing during a mixed CDFT calculation."// &
                          " See code for details. Works only in conjunction with keyword PARALLEL_BUILD.", &
                          usage="LOAD_SCALE <REAL>", type_of_var=real_t, &
                          default_r_val=2.0_dp)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MORE_WORK", &
                          description="Control parameter for dynamic load balancing during a mixed CDFT calculation."// &
                          " See code for details. Works only in conjunction with keyword PARALLEL_BUILD.", &
                          usage="MORE_WORK <INT>", type_of_var=integer_t, &
                          default_i_val=0, repeats=.FALSE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="VERY_OVERLOADED", &
                          description="Control parameter for dynamic load balancing during a mixed CDFT calculation."// &
                          " See code for details. Works only in conjunction with keyword PARALLEL_BUILD.", &
                          usage="VERY_OVERLOADED <REAL>", type_of_var=real_t, &
                          default_r_val=0.0_dp, repeats=.FALSE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BLOCK_DIAGONALIZE", &
                          description="Block diagonalize the CDFT Hamiltonian. Control settings should be given in "// &
                          "section &BLOCK_DIAGONALIZE. All requested electronic couplings are printed out after "// &
                          "block diagonalization. When CDFT-CI and block diagonalization are both requested, "// &
                          "the CI calculation is performed using the block diagonalized Hamiltonian.", &
                          usage="BLOCK_DIAGONALIZE", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      NULLIFY (sub2section)
      CALL create_mixed_cdft_block_section(sub2section)
      CALL section_add_subsection(subsection, sub2section)
      CALL section_release(sub2section)

      CALL create_print_mixed_cdft_section(sub2section)
      CALL section_add_subsection(subsection, sub2section)
      CALL section_release(sub2section)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)
      !
      CALL section_create(subsection, __LOCATION__, name="COUPLING", &
                          description="Coupling between two force_eval: E=(E1+E2 - sqrt((E1-E2)**2+4*H12**2))/2", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="COUPLING_PARAMETER", &
                          description="Coupling parameter H12 used in the coupling", &
                          usage="COUPLING_PARAMETER <REAL>", type_of_var=real_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL section_create(subsection, __LOCATION__, name="RESTRAINT", &
                          description="Restraint between two force_eval: E = E1 + k*(E1-E2-t)**2", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="RESTRAINT_TARGET", &
                          description="Target value of the restraint (t) ", &
                          usage="RESTRAINT_TARGET <REAL>", type_of_var=real_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RESTRAINT_STRENGTH", &
                          description="Strength of the restraint (k) in "// &
                          "k*(E1-E2-t)**2", &
                          usage="RESTRAINT_STRENGTH <REAL>", type_of_var=real_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   ! Adiabatic force eval
   !> FI - CHANGE
   !> Create the input part for the Non Adiabatic Molecular Dynamics

    !> main ADIABATIC section part of the general MIXED section
    CALL section_create(subsection, __LOCATION__, name="ADIABATIC",&
         description="Defines the methods to obtain the adiabatic forces.",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)

    !-----------------------------------------------------------------------
    !> start new sub2section OPTIMIZATION, part of ADIABATIC subsection
    NULLIFY(sub2section)
    CALL section_create(sub2section, __LOCATION__, name="OPTIMIZATION",&
         description="Defines the optimization methods to calculate site,"//&
                      "energies from FIST global energies and forces",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)
    CALL section_add_subsection(subsection,sub2section)

    CALL keyword_create(keyword, __LOCATION__, name="DO_SPEEDUP_LJ",&
         description="If DO_SPEEDUP_LJ is TRUE, the first force_eval section"//&
                     " will only calculate LJ interactions (DEPRECATED KEYWORD)",&
         default_l_val=.True., &
         lone_keyword_l_val=.True.) 
        ! type_of_var=char_t,&
        ! n_var=-1)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="DO_SPEEDUP_INTRA",&
         description="If DO_SPEEDUP_INTRA is TRUE, the first force_eval section will only calculate LJ interactions,"//&
                      " the pair force eval section will calculate intramolecular"//&
                      " interaction for one charged molecule only and the impair for one neutral"//&
                      " molecule only. WARNING: DO_SPEEDUP_LJ should be put to TRUE. ((DEPRECATED KEYWORD)",&
         default_l_val=.True., &
         lone_keyword_l_val=.True.) 
        ! type_of_var=char_t,&
        ! n_var=-1)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SURF_HOP_CHOICE",&
         description="Decides whether to use or not the trivial hopping correction (see e.g. Carof17)",&
         type_of_var=char_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="RK_PROPAGATION",&
         description="Decides which RK scheme is used and the approximation level (see Giannini20)",&
         type_of_var=char_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="REORDERING_STATES_USING_OVERLAP",&
         description="Choose if you want to reorder the states with a tracking alghoritm"//&
                     " (see e.g. Giannini18, Carof19)",&
         default_l_val=.False., &
         lone_keyword_l_val=.True.) 
        ! type_of_var=char_t,&
        ! n_var=-1)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    !> releasing OPTIMIZATION subsection
    CALL section_release(sub2section)
    !-----------------------------------------------------------------------
    !-----------------------------------------------------------------------

    !-----------------------------------------------------------------------
    !> start new sub2section DECOHERENCE, part of ADIABATIC subsection
   NULLIFY(sub2section)
   CALL section_create(sub2section, __LOCATION__, name="DECOHERENCE",&
        description="Defines the decoherence methods,"//&
                     " and related parameters to use (see e.g. Giannini18, Carof19, Carof17).",&
        n_keywords=1, n_subsections=0, repeats=.FALSE.)
   CALL section_add_subsection(subsection,sub2section)

    CALL keyword_create(keyword, __LOCATION__, name="DECOHERENCE_CORRECTIONS",&
         description="Defines the methods to decohere the wavefunction if required.",&
         type_of_var=char_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)
    
    CALL keyword_create(keyword, __LOCATION__, name="DECO_TIME",&
         description="Defines the decoherence time used by the damping (see e.g. Carof19)",&
         type_of_var=char_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SPURIOUS_TRANSFER_CORR",&
         description="Choose if you want to activate the spurious tranfer correction (see e.g. Giannini18).",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.) 
        ! type_of_var=char_t,&
        ! n_var=-1)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="EDC_C",&
         description="C parameter in the Energy-based decoherence correction formula (see e.g. Carof 19)",&
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="EDC_E0",&
         description="E0 parameter in the Energy-based deco. correction formula (see e.g. Carof 19)",&
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="THRESHOLD_TAU_FORCES",&
         description="Threshold used in the force based calculation to avoid"//&
                     " calculating forces for states high in energy (pure dephasing is used instead).",&
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="TEMPERATURE_FG_WIDTH",&
         description="Temperature to define FG width in the force-based formula (see Carof 19)",&
         default_r_val=300.0_dp, type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="DECOHERENCE_CRITERION",&
         description="Threshold criteria related to instantaneous decoherence (see Carof 19)",&
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    !> releasing DECOHERENCE subsection
    CALL section_release(sub2section)
    !-----------------------------------------------------------------------
    !-----------------------------------------------------------------------

    !-----------------------------------------------------------------------
    !> start new sub2section ENERGY_CONSERVATION, part of ADIABATIC subsection
   NULLIFY(sub2section)
   CALL section_create(sub2section, __LOCATION__, name="ENERGY_CONSERVATION",&
        description="Defines the velocity adj,"//&
                     "and related parameters to use (see Carof 17)",&
        n_keywords=1, n_subsections=0, repeats=.FALSE.)
   CALL section_add_subsection(subsection,sub2section)

   CALL keyword_create(keyword, __LOCATION__, name="METHOD_RESCALING",&
        description="Defines the methods to rescale the velocities if required.",&
        type_of_var=char_t)
   CALL section_add_keyword(sub2section,keyword)
   CALL keyword_release(keyword)

   CALL keyword_create(keyword, __LOCATION__, name="METHOD_ADIABATIC_NACV",&
        description="Defines the methods to compute the adiabatic NACV for the rescaling.",&
        type_of_var=char_t)
   CALL section_add_keyword(sub2section,keyword)
   CALL keyword_release(keyword)

   CALL keyword_create(keyword, __LOCATION__, name="METHOD_REVERSAL",&
        description="Defines the methods to reverse the velocities after a frustrated hop if required.",&
        type_of_var=char_t)
   CALL section_add_keyword(sub2section,keyword)
   CALL keyword_release(keyword)

   !> releasing ENERGY_CONSERVATION subsection
   CALL section_release(sub2section)
    !-----------------------------------------------------------------------

    CALL keyword_create(keyword, __LOCATION__, name="METHOD_PROPAGATION",&
         description="Defines the methods to obtain the adiabatic forces usually"//&
                     " FSSH or BORN_OPPENHEIMER (some other"//&
                     " options are not used very often and not have been tested in a while, but they are"//& 
                     " usefull for testing purpose when testing e.g. Rabi Oscillations.",&
         type_of_var=char_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)
 
    CALL keyword_create(keyword, __LOCATION__, name="PRINT_MORE",&
         description="Choose if you want to print more information in FSSH files",&
         default_l_val=.True., &
         lone_keyword_l_val=.TRUE.) 
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="INITIALIZATION",&
         description="Decide how to initiate the system for wavefunction and surface populations.",&
         type_of_var=char_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="REPRESENTATION",&
         description="Decide which representation is used: Diab  or Adiab basis (the latter is deprecated)",&
         type_of_var=char_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="ELECTRONIC_PARTIAL_STEP",&
         description="Number of electronic steps per nuclear step in the RK integration",&
         type_of_var=integer_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="FIRST_DIABAT",&
         description="Index of the molecule on which to start the wavefunction"//&
                     " in case of DIABATIC initialization (corresponding adiabatic state is"//&
                     " chosen as described e.g. in Carof 19)",&
         type_of_var=integer_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="FIRST_ADIABAT",&
         description="Adiabatic state from which the wavefunction is started in"//&
                     " case of ADIABATIC initialization (corresponding diabatic wavefunction is"//&
                     " retrived by projection on the diabatic basis, see Carof 19) ",&
         type_of_var=integer_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SEED",&
         description="Initial seed for the global (pseudo)random number "//&
         " generator tocreate a stream of normally Gaussian "//&
         " distributed random numbers.",&
         default_i_val=2000)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="NUMBER_DIABATIC_STATES",&
         description="Number of (non degenerate) diabatic states to consider"//&
                     " when constructing the Hamiltonian of the system",&
         type_of_var=integer_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="NUMBER_ORBITALS",&
         description="Number of orbitals per sites (e.g. for degenerate states - UNTESTED for !=1 )",&
         type_of_var=integer_t, default_i_val=1)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)


    CALL keyword_create(keyword, __LOCATION__, name="NUCLEAR_TIMESTEP",&
         description="Timestep for atomic motion, must be the same as in MD"//&
                     " section (keyword to remove in future becuase replicated)",&
         type_of_var=real_t, &
         unit_str = "fs")
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="CENTER_OF_MASS",&
         description="Decide if do all electronic propagation and velocities "//&
                     "rescaling into the center-of-mass frame.",&
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="INDEX_ACTIVE_MOLS",&
         description='Specify the index of mols that are active if DECOMP not present', &
         type_of_var=integer_t,  n_var=-1, default_i_vals=(/1/))
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)

    !-----------------------------------------------------------------------
    !> start new sub2section METHOD_SITE_ENERGIES part ADIABATIC subsection
    
   NULLIFY(sub2section,sub3section)
   CALL section_create(sub2section, __LOCATION__, name="METHOD_SITE_ENERGIES",&
        description="Defines the combination of site energies"//&
                     " for the construction of the Hamiltonian and implement the"//&
                     " addition/subtraction scheme for various blocks of H. ",&
        n_keywords=1, n_subsections=0, repeats=.FALSE.)
   CALL section_add_subsection(subsection,sub2section)

    CALL keyword_create(keyword, __LOCATION__, name="MULTI_STATES",&
         description="Tell the H and forces calculation if there are more non-degenerate states "//&
                     "than active molecules (e.g. CT block has N_DxN_A states)",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.FALSE.)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="BLOCK_TYPE",&
         description="Determine the right site energy combination for the"//&
                     " generation of a given Hamiltonian (e.g. FE or CT-FE ..)",&
         type_of_var=char_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

   CALL section_create(sub3section, __LOCATION__, name="CT_BLOCK",&
        description="Defines the CT BLOCK,"//&
                     "and its interactions",&
        n_keywords=1, n_subsections=0, repeats=.FALSE.)
   CALL section_add_subsection(sub2section,sub3section)

    CALL keyword_create(keyword, __LOCATION__, name="ADD_COULOMB_POTENTIAL",&
         description="add screened Coulomb potential in case of CT "//&
                     "states",&
         type_of_var=char_t,&
         default_c_val="NONE")
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)
    CALL keyword_create(keyword,__LOCATION__, name="SHIFT", &
      description="Shift distance r0 applied to the electron-hole distance for the Coulomb barrier. "//&
                 "The reference iCT state distance is shifted as r11 -r0.", &
              default_r_val=0.0_dp, &
              unit_str="angstrom", &
              type_of_var=real_t)
    CALL section_add_keyword(sub3section, keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="REF_DIST_ICT", &
            description="reference value of interfacial distance at the minimum energy configuration"// &
                                               " of the electronic ground state", &
            default_r_val=0.0_dp, &
            unit_str="angstrom", &
            type_of_var=real_t)
    CALL section_add_keyword(sub3section, keyword)
    CALL keyword_release(keyword)
!----------------------------------------------------------------------------
    !two keywords added in ct-block section of SITE ENERGIES M,ETHODS
    !SECTION, onSITE NUMBER specifies number of CT states in system, and
    !XT_CT_OFFSET specifies energy offset between interfacial CT-state
    !and XT manifold -- FI 05/01/24

    CALL keyword_create(keyword, __LOCATION__, name="NUMBER_CT_STATES",&
         description="Number of diabatic states in your full Hamiltonian",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)


    CALL keyword_create(keyword, __LOCATION__, name="XT_CT_OFFSET",&
         description="energy offset between interfacial CT diabat and XT diabats",&
         type_of_var=real_t, default_r_val=0.0_dp)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

!------------------------------------------------------------------------------

    CALL keyword_create(keyword, __LOCATION__, name="DIELECTRIC_SCREENING",&
         description="Dielectric epsilon of the screened Coulomb",&
         type_of_var=real_t)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="ELECTRIC_FIELD_MAGNITUDE",&
         description="Magnitude of the electric field",&
         type_of_var=real_t, &
         default_r_val=0.0_dp)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)


    CALL keyword_create(keyword, __LOCATION__, name="N_DONOR_ATOMS",&
         description="Number of atoms per site",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="N_ACCEPTOR_ATOMS",&
         description="Number of atoms per site",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_",&
         description="The ground state ESP charges in the format:"//&
         "<p><tt>ATOMIC_KIND  LIST NO TRESP</tt></p>",&
         repeats=.TRUE., &
         type_of_var=lchar_t)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="INDEX_DONOR_MOLS",&
         description='Specify the index of donor mols (xyz or topology order)', &
         type_of_var=integer_t,  n_var=-1, default_i_vals=(/1/))
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="INDEX_ACCEPTOR_MOLS",&
         description='Specify the index of acceptor mols (xyz or topology order)', &
         type_of_var=integer_t,  n_var=-1, default_i_vals=(/1/))
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)
    !FI change - introducing logical keyword for CT-state subspace in CT site energy block, defined at t=0
    !then held constant
    CALL keyword_create(keyword, __LOCATION__, name="CT_STATE_SUBSPACE",&
         description="Create subspace of local CT-states based on electron-hole distance cutoff.",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.FALSE.)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

   CALL section_release(sub3section)

   NULLIFY(sub3section)
   CALL section_create(sub3section, __LOCATION__, name="FE_BLOCK",&
        description="Defines the FE Block,"//&
                     "and the interactions",&
        n_keywords=1, n_subsections=0, repeats=.FALSE.)
   CALL section_add_subsection(sub2section,sub3section)

    CALL keyword_create(keyword, __LOCATION__, name="INDEX_EXC_MOLS",&
         description='Specify the index of excitonic mols (xyz or topology order)', &
         type_of_var=integer_t,  n_var=-1, default_i_vals=(/1/))
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL section_release(sub3section)

    NULLIFY(sub3section)
    CALL section_create(sub3section, __LOCATION__, name="FE_CT_BLOCK",&
         description="Defines the FE_CT Block,"//&
                     "and the interactions",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)
    CALL section_add_subsection(sub2section,sub3section)

    CALL keyword_create(keyword, __LOCATION__, name="FE_IS",&
         description="Defines the FE phase as donor or acceptor.",&
         type_of_var=char_t)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

   CALL section_release(sub3section)

    NULLIFY(sub3section)
    CALL section_create(sub3section, __LOCATION__, name="GS_CT_BLOCK",&
         description="Defines the GS-CT recombination Block,"//&
                     "and the interactions",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)
    CALL section_add_subsection(sub2section,sub3section)

    CALL keyword_create(keyword, __LOCATION__, name="CT-GS-RECOMBINATION",&
         description="Enables occurence of neutral ground state in X-SH and couples it to iCT states",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.FALSE.)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    !indices of iCT states that couple to GS, to be determined by user
    CALL keyword_create(keyword, __LOCATION__, name="iCT_INDICES",&
         description='Indices of interfacial CT-diabats that can couple to the neutral GS', &
         type_of_var=integer_t,  n_var=-1, default_i_vals=(/1/))
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="CT_GS_OFFSET",&
         description="energy offset between interfacial CT diabat and neutral ground state",&
         type_of_var=real_t, default_r_val=0.0_dp)
    CALL section_add_keyword(sub3section,keyword)
    CALL keyword_release(keyword)

   !releasing GS-CT recombination section
   CALL section_release(sub3section)

   !> releasing METHOD_SITE_ENERGIES subsection
   CALL section_release(sub2section)

!********************************************************************************

    !> start new sub2section METHOD_COUPLING, part of ADIABATIC subsection
    CALL keyword_create(keyword, __LOCATION__, name="METHOD_COUPLING",&
         description="Defines the method to calculate off-diagonal matrix elements.",&
         type_of_var=char_t)
    CALL section_add_keyword(subsection,keyword)
    CALL keyword_release(keyword)
!********************************************************************************

    !-----------------------------------------------------------------------
    !> start new sub3section FROZEN_COUPLINGS part of METHOD_COUPLING sub2section
    NULLIFY(sub2section) 
    CALL section_create(sub2section, __LOCATION__, name="FROZEN_COUPLINGS",&
         description="Couplings are passed as input and kept frozen during dynamics"//&
                     " (only site energies fluctuate).",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)
    CALL section_add_subsection(subsection,sub2section)

    CALL keyword_create(keyword, __LOCATION__, name="CONNECTIVITY_FRZ_C",&
         description="Decide if we use the connectivity from input",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="INTERACTION_NUMBER",&
         description="Number of interactions included in the Hamiltonian",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_",&
         description="The FRZ COUPLINGS from connectivity in the format:"//&
         "<p><tt>ATOMIC_KIND  LIST NO TRESP</tt></p>",&
         repeats=.TRUE., &
         type_of_var=lchar_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="FIRST_OFF_DIAGONALS_VAL",&
         description="Hab for the first upper and lower diagonals or the Hamitlonian (tridiagonal matrix)",&
         type_of_var=real_t,&
         default_r_val=0.000_dp,    &
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    !> releasing FROZEN_COUPLINGS subsection
    CALL section_release(sub2section)
    !-----------------------------------------------------------------------

    !-----------------------------------------------------------------------
    !> start new sub3section TRESP_COUPLINGS part of METHOD_COUPLING sub2section
    NULLIFY(sub2section) 
    CALL section_create(sub2section, __LOCATION__, name="TRESP_COUPLINGS",&
         description="Uses transition ESP charges to calculate excitonic couplings.",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)
    CALL section_add_subsection(subsection,sub2section)


    CALL keyword_create(keyword, __LOCATION__, name="NUMBER_AOM_ATOMS_PER_SITE",&
         description="Number of atoms per site",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="TRESP_FROM_GAUSSIAN",&
         description="Determines if TRESP are taken from a calculation with Gaussian software."//& 
                     " If so, charges must be divided by sqrt(2). ",&
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)
    CALL keyword_create(keyword, __LOCATION__, name="CUT_OFF_BETWEEN_SITES",&
         description="Cut-off distance over which excitonic couplings are set to zero.",&
         type_of_var=real_t, &
         unit_str="angstrom")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="CUT_OFF_BETWEEN_FE_SITES",&
         description="Cut-off distance over which excitonic couplings are set to zero.",&
         type_of_var=real_t, &
         unit_str="angstrom")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_",&
         description="The TRESP charges in the format:"//&
         "<p><tt>ATOMIC_KIND  LIST NO TRESP</tt></p>",&
         repeats=.TRUE., &
         type_of_var=lchar_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    !> releasing FROZEN_COUPLINGS subsection
    CALL section_release(sub2section)
    !-----------------------------------------------------------------------

    !-----------------------------------------------------------------------
    !> start new sub3section AOM part of METHOD_COUPLING sub2section
    NULLIFY(sub2section)
    CALL section_create(sub2section, __LOCATION__, name="AOM",&
         description="Uses AOM to calculate couplings.",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)
    CALL section_add_subsection(subsection,sub2section)

    CALL keyword_create(keyword, __LOCATION__, name="NUMBER_AOM_ATOMS_PER_SITE",&
         description="Number of atoms per site",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="CUT_OFF_BETWEEN_SITES",&
         description="Cut-off distance over which electronic couplings are set to zero.",&
         type_of_var=real_t, &
         unit_str="angstrom")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="CUT_OFF_CONNECTIVITY",&
         description="Distance cut-off for H_ab calculation",&
         type_of_var=real_t, &
         unit_str="bohr")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR",&
         description="Hab = C*Sab. This is the scaling C parametrized prior simulation (see Gajdos 14)",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_DONOR",&
         description="Hab = C*Sab. This is the scaling C for the donor phase",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_ACCEPTOR",&
         description="Hab = C*Sab. This is the scaling C for the acceptor phase",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_FECT",&
         description="Hab = C*Sab. This is the scaling C for the FE-CT coupling",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_RECOMB",&
         description="Hab = C*Sab. Scaling factor for HOMO-LUMO coupling between 2 molecules; applies to 1 and 2-phase systems",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_e-e",&
         description="Hab = C*Sab. This is the scaling C for e-e coupling in the single-phase system",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_h-h",&
         description="Hab = C*Sab. This is the scaling C for h-h coupling in the single-phase system",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_fect_etransfer",&
         description="Hab = C*Sab. This is the scaling C for fe-ct coupling which happens via e-transfer",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="SCALING_FACTOR_fect_htransfer",&
         description="Hab = C*Sab. This is the scaling C for fe-ct coupling which happens via h-transfer",&
         type_of_var=real_t,&
         unit_str="hartree")
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="CBAR",&
         description="Sab constant factor (Not used for fast porpagation)",&
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="ATOMIC_OVERLAP_CUTOFF",&
         description="An atomic overlap cutoff",&
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="RANDOM_DERIVATIVE",&
         description="Decide if we use forward and backward derivative "//&
                      "in a random way (True) or only forward (False). (NOTE: keep it True).",&
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="ANALYTICS",&
         description="Decide if we use the analytical equation rather than "//&
                      "the numerical expression. Only for 2x2 systems and useful for testing purpose only.",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.FALSE.)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="MULTIPLE_TIME_STEP",&
         description="Optimization for code speed up. Number of steps to skip"//&
                      " before the next gradient calculation. See Giannini 20 for details.",&
         type_of_var=integer_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)


    CALL keyword_create(keyword, __LOCATION__, name="NACV_INCREMENT",&
         description="Spatial Increment to calculate the NACV with Finite Difference. (see Spencer 16).",&
         default_r_val=0.00188972598_dp,    &
         unit_str="bohr",                   &
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_",&
         description="The HOMO coefficient in the format:"//&
         "<p><tt>ATOMIC_KIND  LIST NO HOMOS HOMOP</tt></p>",&
         repeats=.TRUE., &
         type_of_var=lchar_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="STO_EXPONENTS",&
         description="Slater-type orbital mu exponential coeffs",&
         type_of_var=lchar_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="STO_RMIN",&
         description="Spline rmin",&
         default_r_val=0.005_dp,    &
         unit_str="bohr",                   &
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="STO_RMAX",&
         description="Spline rmax",&
         default_r_val=19.08622_dp,    &
         unit_str="bohr",                   &
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="STO_DR",&
         description="Spline dr",&
         default_r_val=0.4_dp,    &
         unit_str="bohr",                   &
         type_of_var=real_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="STO_DEBUG",&
         description="Write spline debug info",&
         default_i_val=0,    &
         type_of_var=integer_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    !> releasing AOM subsection
    CALL section_release(sub2section)
    !-----------------------------------------------------------------------

    !> WAVEFUNCTION_RESTART subsection part of ADIABATIC section
    NULLIFY(sub2section)
    CALL section_create(sub2section, __LOCATION__, name="WAVEFUNCTION_RESTART",&
         description="WF restart section (in case one wants to use the restart file capability)",&
         n_keywords=1, n_subsections=0, repeats=.FALSE.)

    CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_",&
         description="Diabatic WF cofficients in the format:"//&
         "molecule orbital real imaginary",&
         repeats=.TRUE., &
         type_of_var=lchar_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="ACTIVE_STATE_RESTART",&
         description="Active state for the restart (must be the same as the one where the run stopped)",&
         default_i_val=-1, type_of_var=integer_t)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL keyword_create(keyword, __LOCATION__, name="RESTART_KEY",&
         description="Decides whether to use the restart file capability",&
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
    CALL section_add_keyword(sub2section,keyword)
    CALL keyword_release(keyword)

    CALL section_add_subsection(subsection,sub2section)
    CALL section_release(sub2section)

    CALL section_create(sub2section, __LOCATION__, name="PRINT",&
         description="Section of possible print options in ADIABATIC env.",&
         n_keywords=0, n_subsections=1, repeats=.FALSE.)

    NULLIFY(print_key)

    CALL cp_print_key_section_create(print_key, __LOCATION__, "PROGRAM_RUN_INFO",&
         description="Controls the printing of information during the evaluation of "//&
         "the mixed environment. ",&
         print_level=low_print_level,add_last=add_last_numeric,filename="__STD_OUT__")
    CALL section_add_subsection(section,print_key)
    CALL section_release(print_key)

    CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="COEFFICIENTS",&
          description="Controls the output of the wavefunction coefficients (diabatic basis).",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)
    !----------PC
     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="PVECS",&
          description="Controls the output of the p-vectors for PCs visualisation script.",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)
     !-------------------

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="POPULATIONS",&
          description="Controls the output of the diabatic populations.",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="ADIAB_POPULATIONS",&
          description="Controls the output of the Adiabatic populations.",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="ADIABAT_ENERGIES",&
          description="Controls the output of the adiabatic energies.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "hartree")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="SITE_ENERGIES",&
          description="Controls the output of the site energies.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "hartree")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="OFF_DIAGONALS",&
          description="Controls the output of the couplings.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "hartree")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="HAMILTONIAN",&
          description="Controls the output of the Hamiltonian.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "hartree")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="PSEUDO_HAMILTONIAN",&
          description="Controls the output of the Hamiltonian in the pseudo format (to save storage space).",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "hartree")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="ACTIVE_STATE_INFO",&
          description="Print the info relative to the active state (state, energy, wavefunction.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "hartree")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="SH_INFO",&
          description="Prints the info relative to the surface hopping event:"//&
          "Probability, Frustrated Hop, Decoherence, etc.", &
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="NEW_STATE_INDICES",&
          description="Prints the mapping of the adiabatic state indices of the previous timestep onto the new timestep", &
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="NACE",&
          description="Controls the output of the diabatic NACE.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "fs^-1")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="SURFACE_WF",&
          description="Prints out diabatic coefficients of active surface wavefunction.",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="NACV",&
          description="Controls the output of the diabatic NACV.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "bohr^-1")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="HOP_NACV",&
          description="Controls the output of the adiabatic NACV.",&
          common_iter_levels=1,&
          filename="",         &
          unit_str = "bohr^-1")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="DENSITY_MATRIX",&
          description="Controls the output of the density matrix (diabatic basis).",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="STATE",&
          description="Controls the output of the present state.",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

     CALL cp_print_key_section_create(print_key, __LOCATION__, &
          name="EXACT_FORCES",&
          description="Controls the output of the exact forces in case of ANALYTICS.",&
          common_iter_levels=1,&
          filename="")
     CALL section_add_subsection(sub2section,print_key)
     CALL section_release(print_key)

    CALL section_add_subsection(subsection,sub2section)
    CALL section_release(sub2section)
    CALL section_add_subsection(section,subsection)
    CALL section_release(subsection)
   !> FI - END CHANGE


      ! Multiple force_eval
      CALL section_create(subsection, __LOCATION__, name="GENERIC", &
                          description="User driven coupling between two or more force_eval.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="MIXING_FUNCTION", &
                          description="Specifies the mixing functional form in mathematical notation.", &
                          usage="MIXING_FUNCTION (E1+E2-LOG(E1/E2))", type_of_var=lchar_t, &
                          n_var=1)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="VARIABLES", &
                          description="Defines the variables of the functional form. To allow an efficient"// &
                          " mapping the order of the energy variables will be considered identical to the"// &
                          " order of the force_eval in the force_eval_order list.", &
                          usage="VARIABLES x", type_of_var=char_t, &
                          n_var=-1)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PARAMETERS", &
                          description="Defines the parameters of the functional form", &
                          usage="PARAMETERS a b D", type_of_var=char_t, &
                          n_var=-1, repeats=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="VALUES", &
                          description="Defines the values of parameter of the functional form", &
                          usage="VALUES ", type_of_var=real_t, &
                          n_var=-1, repeats=.TRUE., unit_str="internal_cp2k")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="UNITS", &
                          description="Optionally, allows to define valid CP2K unit strings for each parameter value. "// &
                          "It is assumed that the corresponding parameter value is specified in this unit.", &
                          usage="UNITS angstrom eV*angstrom^-1 angstrom^1 K", type_of_var=char_t, &
                          n_var=-1, repeats=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DX", &
                          description="Parameter used for computing the derivative with the Ridders' method.", &
                          usage="DX <REAL>", default_r_val=0.1_dp, unit_str="bohr")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ERROR_LIMIT", &
                          description="Checks that the error in computing the derivative is not larger than "// &
                          "the value set; in case error is larger a warning message is printed.", &
                          usage="ERROR_LIMIT <REAL>", default_r_val=1.0E-12_dp)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! Mapping of atoms
      NULLIFY (sub2section, sub3section)
      CALL section_create(subsection, __LOCATION__, name="MAPPING", &
                          description="Defines the mapping of atoms for the different force_eval with the mixed force_eval."// &
                          " The default is to have a mapping 1-1 between atom index (i.e. all force_eval share the same"// &
                          " geometrical structure). The mapping is based on defining fragments and the mapping the"// &
                          " fragments between the several force_eval and the mixed force_eval", &
                          n_keywords=1, n_subsections=0, repeats=.TRUE.)

      ! Mixed force_eval
      CALL section_create(sub2section, __LOCATION__, name="FORCE_EVAL_MIXED", &
                          description="Defines the fragments for the mixed force_eval (reference)", &
                          n_keywords=1, n_subsections=0, repeats=.TRUE.)

      CALL section_create(sub3section, __LOCATION__, name="FRAGMENT", &
                          description="Fragment definition", &
                          n_keywords=1, n_subsections=0, repeats=.TRUE.)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Defines the index of the fragment defined", &
                          usage="<INTEGER>", type_of_var=integer_t, n_var=1)
      CALL section_add_keyword(sub3section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_", &
                          description="Starting and ending atomic index defining one fragment must be provided", &
                          usage="{Integer} {Integer}", type_of_var=integer_t, n_var=2, repeats=.TRUE.)
      CALL section_add_keyword(sub3section, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(sub2section, sub3section)
      CALL section_release(sub3section)
      CALL section_add_subsection(subsection, sub2section)
      CALL section_release(sub2section)

      ! All other force_eval
      CALL section_create(sub2section, __LOCATION__, name="FORCE_EVAL", &
                          description="Defines the fragments and the mapping for each force_eval (an integer index (ID) "// &
                          "needs to be provided as parameter)", &
                          n_keywords=1, n_subsections=0, repeats=.TRUE.)

      CALL keyword_create( &
         keyword, __LOCATION__, name="DEFINE_FRAGMENTS", &
         description="Specify the fragments definition of the force_eval through the fragments of the"// &
         " force_eval_mixed. This avoids the pedantic definition of the fragments for the force_eval,"// &
         " assuming the order of the fragments for the specified force_eval is the same as the sequence"// &
         " of integers provided. Easier to USE should be preferred to the specification of the single fragments.", &
         usage="DEFINE_FRAGMENTS <INTEGER> .. <INTEGER>", type_of_var=integer_t, n_var=-1)
      CALL section_add_keyword(sub2section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Defines the index of the force_eval for which fragments and mappings are provided", &
                          usage="<INTEGER>", type_of_var=integer_t, n_var=1)
      CALL section_add_keyword(sub2section, keyword)
      CALL keyword_release(keyword)

      CALL section_create(sub3section, __LOCATION__, name="FRAGMENT", &
                          description="Fragment definition", &
                          n_keywords=1, n_subsections=0, repeats=.TRUE.)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Defines the index of the fragment defined", &
                          usage="<INTEGER>", type_of_var=integer_t, n_var=1)
      CALL section_add_keyword(sub3section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_", &
                          description="Starting and ending atomic index defining one fragment must be provided", &
                          usage="{Integer} {Integer}", type_of_var=integer_t, n_var=2, repeats=.FALSE.)
      CALL section_add_keyword(sub3section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAP", &
                          description="Provides the index of the fragment of the MIXED force_eval mapped on the"// &
                          " locally defined fragment.", &
                          usage="MAP <INTEGER>", type_of_var=integer_t, n_var=1, repeats=.FALSE.)
      CALL section_add_keyword(sub3section, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(sub2section, sub3section)
      CALL section_release(sub3section)
      CALL section_add_subsection(subsection, sub2section)
      CALL section_release(sub2section)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_print_mix_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)
   END SUBROUTINE create_mix_section

! **************************************************************************************************
!> \brief Create the print section for mixed
!> \param section the section to create
!> \author teo
! **************************************************************************************************
   SUBROUTINE create_print_mix_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(section_type), POINTER                        :: print_key

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="print", &
                          description="Section of possible print options in MIXED env.", &
                          n_keywords=0, n_subsections=1, repeats=.FALSE.)

      NULLIFY (print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "PROGRAM_RUN_INFO", &
                                       description="Controls the printing of information during the evaluation of "// &
                                       "the mixed environment. ", &
                                       print_level=low_print_level, add_last=add_last_numeric, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "DIPOLE", &
                                       description="Controls the printing of dipole information. "// &
                                       "Requires the DIPOLE calculation be active for all subforce_eval.", &
                                       print_level=medium_print_level, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)
   END SUBROUTINE create_print_mix_section

! **************************************************************************************************
!> \brief Create the print section specific to mixed CDFT (forked from print_mix_section)
!> \param section the section to create
!> \author Nico Holmberg [06.2017]
! **************************************************************************************************
   SUBROUTINE create_print_mixed_cdft_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="print", &
                          description="Section of possible print options for the mixed CDFT environment.", &
                          n_keywords=0, n_subsections=1, repeats=.FALSE.)

      NULLIFY (print_key, keyword)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "PROGRAM_RUN_INFO", &
                                       description="Controls the printing of information during the evaluation of "// &
                                       "the mixed CDFT environment. ", &
                                       print_level=low_print_level, add_last=add_last_numeric, filename="__STD_OUT__")

      CALL keyword_create(keyword, __LOCATION__, name="MO_OVERLAP_MATRIX", &
                          description="Controls the printing of the MO overlap matrices between CDFT states. "// &
                          "The matrices are printed out in plain text.", &
                          usage="MO_OVERLAP_MATRIX TRUE", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MO_OVERLAP_EIGENVALUES", &
                          description="Controls the printing of the eigenvalues/singular values of the CDFT MO overlap "// &
                          "matrices. The product of the eigenvalues/singular values is the CDFT MO overlap. "// &
                          "Useful mainly for checking which singular values will get screened for a particular EPS_SVD.", &
                          usage="MO_OVERLAP_EIGENVALUES TRUE", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_print_mixed_cdft_section
! **************************************************************************************************
!> \brief Creates the control section used to setup block diagonalization of the mixed
!>        CDFT Hamiltonian matrix
!> \param section the section to create
!> \author Nico Holmberg [11.2017]
! **************************************************************************************************
   SUBROUTINE create_mixed_cdft_block_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="BLOCK_DIAGONALIZE", &
                          description="Control section to setup block diagonalization of the mixed CDFT Hamiltonian. "// &
                          "Constructs a new Hamiltonian by diagonalizing the initial matrix within each block and "// &
                          "by rotating the off-diagonal blocks (which represent the interactions between different "// &
                          "blocks) by the eigenvectors of diagonal blocks.", &
                          n_keywords=2, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="BLOCK", &
                          description="Defines which CDFT states are included in a block. Each repetition of this keyword "// &
                          "defines a new block. The Hamiltonian matrix elements of the requested states are collected "// &
                          "into a new matrix and subsequently diagonalized. The eigenvectors of this matrix are used to "// &
                          "rotate the matrix blocks describing the interactions between blocks.", &
                          usage="BLOCK 1 2", repeats=.TRUE., &
                          type_of_var=integer_t, n_var=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="IGNORE_EXCITED", &
                          description="Ignore excited states related to each block when constructing the new mixed "// &
                          "CDFT Hamiltonian. This reduces the dimensionality of the Hamiltonian.", &
                          usage="IGNORE_EXCITED FALSE", type_of_var=logical_t, &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RECURSIVE_DIAGONALIZATION", &
                          description="Perform block diagonalization recursively until only two blocks remain. "// &
                          "For example, if the elements of a 8x8 matrix are first collected into 4 blocks "// &
                          "(using keyword BLOCK), this keyword will transform the matrix to a 2x2 matrix "// &
                          "(8x8 -> 4x4 -> 2x2). In this example, the blocks of the 2x2 matrix would be "// &
                          "assembled from the first and last 2 blocks of the 4x4 matrix.", &
                          usage="RECURSIVE_DIAGONALIZATION TRUE", type_of_var=logical_t, &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_mixed_cdft_block_section

END MODULE input_cp2k_mixed
