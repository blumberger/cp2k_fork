!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE pair_potential_coulomb

   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: oorootpi
   !FI - CHANGE - import DSF ewald types
   USE pw_poisson_types,                ONLY: do_ewald_dsf, &
                                              do_ewald_fssh_dsf, &
                                              do_ewald_none
   !FI - END CHANGE
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'pair_potential_coulomb'

   PUBLIC :: potential_coulomb

CONTAINS

! **************************************************************************************************
!> \brief Evaluates the electrostatic energy and force
!> \param r2 ...
!> \param fscalar ...
!> \param qfac ...
!> \param ewald_type ...
!> \param alpha ...
!> \param beta ...
!> \param interaction_cutoff ...
!> \return ...
!> \author Toon.Verstraelen@gmail.com
! **************************************************************************************************
   !FI - CHANGE - added optional dsf_cutoff, rc arguments (ported from flavoured-cptk)
   FUNCTION potential_coulomb(r2, fscalar, qfac, ewald_type, alpha, beta, &
                              interaction_cutoff, dsf_cutoff, rc)
   !FI - END CHANGE

      REAL(KIND=dp), INTENT(IN)                          :: r2
      REAL(KIND=dp), INTENT(INOUT)                       :: fscalar
      REAL(KIND=dp), INTENT(IN)                          :: qfac
      INTEGER, INTENT(IN)                                :: ewald_type
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta, interaction_cutoff
      !FI - CHANGE - added optional DSF arguments
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: dsf_cutoff, rc
      !FI - END CHANGE
      REAL(KIND=dp)                                      :: potential_coulomb

      REAL(KIND=dp), PARAMETER :: two_over_sqrt_pi = 2.0_dp*oorootpi

      !FI - CHANGE - added r_rc
      REAL(KIND=dp)                                      :: r, r_rc, x1, x2
      !FI - END CHANGE

      r = SQRT(r2)
      IF (beta > 0.0_dp) THEN
         IF (ewald_type == do_ewald_none) THEN
            x2 = r*beta
            potential_coulomb = erf(x2)/r
            fscalar = fscalar + qfac*(potential_coulomb - &
                                      two_over_sqrt_pi*EXP(-x2*x2)*beta)/r2
         ELSE
            x1 = alpha*r
            x2 = r*beta
            potential_coulomb = (erf(x2) - erf(x1))/r
            fscalar = fscalar + qfac*(potential_coulomb + &
                                      two_over_sqrt_pi*(EXP(-x1*x1)*alpha - EXP(-x2*x2)*beta))/r2
         END IF
      ELSE
         IF (ewald_type == do_ewald_none) THEN
            potential_coulomb = 1.0_dp/r
            fscalar = fscalar + qfac*potential_coulomb/r2
         !FI - CHANGE - Damped Shifted Forces branch (ported from flavoured-cptk)
         ELSE IF (ewald_type == do_ewald_dsf .OR. ewald_type == do_ewald_fssh_dsf) THEN
            ! Damped Shifted Forces
            IF (.NOT. (PRESENT(dsf_cutoff) .AND. PRESENT(rc))) &
               CPABORT("Please specify a cutoff for your DSF simulation.")
            IF (r > rc) THEN
               potential_coulomb = 0.0_dp
               RETURN
            END IF
            x1 = alpha*r
            r_rc = r - rc
            potential_coulomb = erfc(x1)/r
            fscalar = fscalar + qfac*((potential_coulomb + &
                                       two_over_sqrt_pi*alpha*EXP(-x1*x1))/r2 - dsf_cutoff/r)
            potential_coulomb = qfac*(potential_coulomb - interaction_cutoff + dsf_cutoff*r_rc)
            RETURN
         !FI - END CHANGE
         ELSE
            x1 = alpha*r
            potential_coulomb = erfc(x1)/r
            fscalar = fscalar + qfac*(potential_coulomb + &
                                      two_over_sqrt_pi*EXP(-x1*x1)*alpha)/r2
         END IF
      END IF

      potential_coulomb = qfac*(potential_coulomb - interaction_cutoff)

   END FUNCTION potential_coulomb

END MODULE pair_potential_coulomb
