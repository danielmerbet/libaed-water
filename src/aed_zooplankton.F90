!###############################################################################
!#                                                                             #
!# aed_zooplankton.F90                                                         #
!#                                                                             #
!#  Developed by :                                                             #
!#      AquaticEcoDynamics (AED) Group                                         #
!#      School of Agriculture and Environment                                  #
!#      The University of Western Australia                                    #
!#                                                                             #
!#      http://aquatic.science.uwa.edu.au/                                     #
!#                                                                             #
!#  Copyright 2013-2026 : The University of Western Australia                  #
!#                                                                             #
!#   AED is free software: you can redistribute it and/or modify               #
!#   it under the terms of the GNU General Public License as published by      #
!#   the Free Software Foundation, either version 3 of the License, or         #
!#   (at your option) any later version.                                       #
!#                                                                             #
!#   AED is distributed in the hope that it will be useful,                    #
!#   but WITHOUT ANY WARRANTY; without even the implied warranty of            #
!#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the             #
!#   GNU General Public License for more details.                              #
!#                                                                             #
!#   You should have received a copy of the GNU General Public License         #
!#   along with this program.  If not, see <http://www.gnu.org/licenses/>.     #
!#                                                                             #
!#   -----------------------------------------------------------------------   #
!#                                                                             #
!# Created October 2011                                                        #
!#                                                                             #
!###############################################################################
!                                                                              !
!         .----------------.  .----------------.  .----------------.           !
!         | .--------------. || .--------------. || .--------------. |         !
!         | |   ________   | || |     ____     | || |     ____     | |         !
!         | |  |  __   _|  | || |   .'    `.   | || |   .'    `.   | |         !
!         | |  |_/  / /    | || |  /  .--.  \  | || |  /  .--.  \  | |         !
!         | |     .'.' _   | || |  | |    | |  | || |  | |    | |  | |         !
!         | |   _/ /__/ |  | || |  \  `--'  /  | || |  \  `--'  /  | |         !
!         | |  |________|  | || |   `.____.'   | || |   `.____.'   | |         !
!         | |              | || |              | || |              | |         !
!         | '--------------' || '--------------' || '--------------' |         !
!         '----------------'  '----------------'  '----------------'           !
!                                                                              !
!###############################################################################

#include "aed.h"

#define _PHYLEN_ 3
#define _PHYMOD_ 'PHY'
#define _OGMPOC_ 'OGM'

MODULE aed_zooplankton
!-------------------------------------------------------------------------------
!  aed_zooplankton --- multi zooplankton biogeochemical model
!-------------------------------------------------------------------------------
   USE aed_core
   USE aed_util
   USE aed_zoop_utils

   IMPLICIT NONE

   PRIVATE   ! By default make everything private
!
   PUBLIC aed_zooplankton_data_t
!

   TYPE,extends(aed_model_data_t) :: aed_zooplankton_data_t
      !# Variable identifiers
      INTEGER  :: id_zoo(MAX_ZOOP_TYPES)
      INTEGER  :: id_Nexctarget,id_Nmorttarget
      INTEGER  :: id_Pexctarget,id_Pmorttarget
      INTEGER  :: id_Cexctarget,id_Cmorttarget
      INTEGER  :: id_DOupttarget
      INTEGER  :: id_tem, id_sal, id_oxy
      INTEGER  :: id_grz,id_resp,id_mort
      !# GLM4-AED3 patch (zoo_rest_eggs): resting-egg bank in the sediment
      INTEGER  :: id_egg(MAX_ZOOP_TYPES)
      INTEGER  :: id_egg_prod, id_egg_hatch, id_egg_loss
      LOGICAL  :: simEggBank
      AED_REAL :: w_egg, R_hatch, T_hatch, dT_hatch, R_egg_loss


      !# Model parameters
      INTEGER  :: num_zoops
      TYPE(zoop_data_t),DIMENSION(:),ALLOCATABLE :: zoops
      LOGICAL  :: simDNexcr, simDPexcr, simDCexcr
      LOGICAL  :: simPNexcr, simPPexcr, simPCexcr
      LOGICAL  :: simZoopFeedback

     CONTAINS
         PROCEDURE :: define            => aed_define_zooplankton
         PROCEDURE :: calculate         => aed_calculate_zooplankton
         PROCEDURE :: calculate_benthic => aed_calculate_benthic_zooplankton
!        PROCEDURE :: mobility          => aed_mobility_zooplankton
!        PROCEDURE :: light_extinction  => aed_light_extinction_zooplankton
!        PROCEDURE :: delete            => aed_delete_zooplankton

   END TYPE

! MODULE GLOBALS
   INTEGER  :: diag_level = 10                ! 0 = no diagnostic outputs
                                             !     except diagnostics required by
                                             !     state calculations/coupling
                                              ! 1 = basic diagnostic outputs
                                              ! 2 = flux rates, and supporitng
                                              ! 3 = other metrics
                                              !10 = all debug & checking outputs

!===============================================================================
CONTAINS


!###############################################################################
INTEGER FUNCTION load_csv(dbase, zoop_param, dbsize)
!-------------------------------------------------------------------------------
   USE aed_csv_reader
!-------------------------------------------------------------------------------
!ARGUMENTS
   CHARACTER(len=*),INTENT(in) :: dbase
   TYPE(zoop_param_t),INTENT(out) :: zoop_param(MAX_ZOOP_TYPES)
   INTEGER,INTENT(out) :: dbsize
!
!LOCALS
   INTEGER :: unit, nccols, ccol, dcol
   CHARACTER(len=32),POINTER,DIMENSION(:) :: csvnames
   CHARACTER(len=32) :: name
   TYPE(AED_SYMBOL),DIMENSION(:),ALLOCATABLE :: values
   INTEGER :: idx_col = 0, idx_pry = 0
   LOGICAL :: meh
   INTEGER :: ret = 0
!
!BEGIN
!-------------------------------------------------------------------------------
   dbsize = 0
   unit = aed_csv_read_header(dbase, csvnames, nccols)
   IF (unit <= 0) THEN
      load_csv = -1
      RETURN !# No file found
   ENDIF

   ALLOCATE(values(nccols))

   DO WHILE ( aed_csv_read_row(unit, values) )
      DO ccol=2,nccols
         dcol = ccol - 1
         zoop_param(dcol)%zoop_name = csvnames(ccol)

         CALL copy_name(values(1), name)
         SELECT CASE (name)
            CASE ('zoop_initial')      ; zoop_param(dcol)%zoop_initial   = extract_double(values(ccol))
            CASE ('min_zoo')           ; zoop_param(dcol)%min_zoo        = extract_double(values(ccol))
            CASE ('Rgrz_zoo')          ; zoop_param(dcol)%Rgrz_zoo       = extract_double(values(ccol))
            CASE ('fassim_zoo')        ; zoop_param(dcol)%fassim_zoo     = extract_double(values(ccol))
            CASE ('Kgrz_zoo')          ; zoop_param(dcol)%Kgrz_zoo       = extract_double(values(ccol))
            CASE ('theta_grz_zoo')     ; zoop_param(dcol)%theta_grz_zoo  = extract_double(values(ccol))
            CASE ('Rresp_zoo')         ; zoop_param(dcol)%Rresp_zoo      = extract_double(values(ccol))
            CASE ('Rmort_zoo')         ; zoop_param(dcol)%Rmort_zoo      = extract_double(values(ccol))
            CASE ('ffecal_zoo')        ; zoop_param(dcol)%ffecal_zoo     = extract_double(values(ccol))
            CASE ('fexcr_zoo')         ; zoop_param(dcol)%fexcr_zoo      = extract_double(values(ccol))
            CASE ('ffecal_sed')        ; zoop_param(dcol)%ffecal_sed     = extract_double(values(ccol))
            CASE ('theta_resp_zoo')    ; zoop_param(dcol)%theta_resp_zoo = extract_double(values(ccol))
            CASE ('Tstd_zoo')          ; zoop_param(dcol)%Tstd_zoo       = extract_double(values(ccol))
            CASE ('Topt_zoo')          ; zoop_param(dcol)%Topt_zoo       = extract_double(values(ccol))
            CASE ('Tmax_zoo')          ; zoop_param(dcol)%Tmax_zoo       = extract_double(values(ccol))
            CASE ('saltfunc_zoo')      ; zoop_param(dcol)%saltfunc_zoo   = extract_integer(values(ccol))
            CASE ('Smin_zoo')          ; zoop_param(dcol)%Smin_zoo       = extract_double(values(ccol))
            CASE ('Smax_zoo')          ; zoop_param(dcol)%Smax_zoo       = extract_double(values(ccol))
            CASE ('Sint_zoo')          ; zoop_param(dcol)%Sint_zoo       = extract_double(values(ccol))
            CASE ('INC_zoo')           ; zoop_param(dcol)%INC_zoo        = extract_double(values(ccol))
            CASE ('IPC_zoo')           ; zoop_param(dcol)%IPC_zoo        = extract_double(values(ccol))
            CASE ('DOmin_zoo')         ; zoop_param(dcol)%DOmin_zoo      = extract_double(values(ccol))
            CASE ('Cmin_grz_zoo')      ; zoop_param(dcol)%Cmin_grz_zoo   = extract_double(values(ccol))
            CASE ('num_prey')          ; zoop_param(dcol)%num_prey       = extract_integer(values(ccol))

            CASE DEFAULT
                 idx_pry = indexed_field('prey(', ')%zoop_prey', MAX_ZOOP_PREY, name)
                 IF ( idx_pry > 0 ) THEN
                       CALL copy_name(values(ccol), zoop_param(dcol)%prey(idx_pry)%zoop_prey)
                 ELSE
                    idx_pry = indexed_field('prey(', ')%Pzoo_prey', MAX_ZOOP_PREY, name)
                    IF ( idx_pry > 0 ) THEN
                       zoop_param(dcol)%prey(idx_pry)%Pzoo_prey = extract_double(values(ccol))
                    ELSE
                       print *, 'Unknown row "', TRIM(name), '"'
                    ENDIF
                 ENDIF

         END SELECT
      ENDDO
   ENDDO

   meh = aed_csv_close(unit)
   !# don't care if close fails

   IF (ASSOCIATED(csvnames)) DEALLOCATE(csvnames)
   IF (ALLOCATED(values))    DEALLOCATE(values)

   dbsize = nccols-1
   load_csv = ret
END FUNCTION load_csv
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


!###############################################################################
SUBROUTINE aed_zooplankton_load_params(data, dbase, count, list)
!-------------------------------------------------------------------------------
!ARGUMENTS
   CLASS (aed_zooplankton_data_t),INTENT(inout) :: data
   CHARACTER(len=*),INTENT(in) :: dbase
   INTEGER,INTENT(inout)       :: count !Number of zooplankton groups
   INTEGER,INTENT(in)          :: list(*) !List of zooplankton groups to simulate
!
!LOCALS
   INTEGER  :: status, dbsize

   INTEGER  :: i,j,tfil,sort_i(MAX_ZOOP_PREY)
   AED_REAL :: Pzoo_prey(MAX_ZOOP_PREY)

   TYPE(zoop_param_t),ALLOCATABLE :: zoop_param(:)
   NAMELIST /zoop_params/ zoop_param         ! %% zoop_param_t - see aed_zoop_utils
!-------------------------------------------------------------------------------
!BEGIN
    ALLOCATE(zoop_param(MAX_ZOOP_TYPES))
    SELECT CASE (param_file_type(dbase))
       CASE (CSV_TYPE)
           status = load_csv(dbase, zoop_param, dbsize)
       CASE (NML_TYPE)
           print*,"nml format parameter file is deprecated. Please update to CSV format"
           open(NEWUNIT=tfil,file=dbase, status='OLD',iostat=status)
           IF (status /= 0) STOP 'Error opening zoop_params namelist file'
           read(tfil,nml=zoop_params,iostat=status)
           close(tfil)
           dbsize = 0
           DO i=1,MAX_ZOOP_TYPES
              IF (zoop_param(i)%zoop_name == '') EXIT
              dbsize = dbsize + 1
           ENDDO
       CASE DEFAULT
           print *,'Unknown file type "',TRIM(dbase),'"'; status=1
    END SELECT
    IF (status /= 0) STOP 'Error reading namelist zoop_params'

    data%num_zoops = 0
    allocate(data%zoops(count))
    DO i=1,count
       IF ( list(i) < 1 .OR. list(i) > dbsize ) EXIT  !# bad index, exit the loop
       data%num_zoops = data%num_zoops + 1
       ! Assign parameters from database to simulated groups
       data%zoops(i)%zoop_name         = zoop_param(list(i))%zoop_name
       data%zoops(i)%zoop_initial      = zoop_param(list(i))%zoop_initial
       data%zoops(i)%min_zoo           = zoop_param(list(i))%min_zoo
       data%zoops(i)%Rgrz_zoo          = zoop_param(list(i))%Rgrz_zoo/secs_per_day
       data%zoops(i)%fassim_zoo        = zoop_param(list(i))%fassim_zoo
       data%zoops(i)%Kgrz_zoo          = zoop_param(list(i))%Kgrz_zoo
       data%zoops(i)%theta_grz_zoo     = zoop_param(list(i))%theta_grz_zoo
       data%zoops(i)%Rresp_zoo         = zoop_param(list(i))%Rresp_zoo/secs_per_day
       data%zoops(i)%Rmort_zoo         = zoop_param(list(i))%Rmort_zoo/secs_per_day
       data%zoops(i)%ffecal_zoo        = zoop_param(list(i))%ffecal_zoo
       data%zoops(i)%fexcr_zoo         = zoop_param(list(i))%fexcr_zoo
       data%zoops(i)%ffecal_sed        = zoop_param(list(i))%ffecal_sed
       data%zoops(i)%theta_resp_zoo    = zoop_param(list(i))%theta_resp_zoo
       data%zoops(i)%Tstd_zoo          = zoop_param(list(i))%Tstd_zoo
       data%zoops(i)%Topt_zoo          = zoop_param(list(i))%Topt_zoo
       data%zoops(i)%Tmax_zoo          = zoop_param(list(i))%Tmax_zoo
       data%zoops(i)%saltfunc_zoo      = zoop_param(list(i))%saltfunc_zoo
       data%zoops(i)%Smin_zoo          = zoop_param(list(i))%Smin_zoo
       data%zoops(i)%Smax_zoo          = zoop_param(list(i))%Smax_zoo
       data%zoops(i)%Sint_zoo          = zoop_param(list(i))%Sint_zoo
       data%zoops(i)%INC_zoo           = zoop_param(list(i))%INC_zoo
       data%zoops(i)%IPC_zoo           = zoop_param(list(i))%IPC_zoo
       data%zoops(i)%simDOlim          = zoop_param(list(i))%simDOlim
       data%zoops(i)%DOmin_zoo         = zoop_param(list(i))%DOmin_zoo
       data%zoops(i)%Cmin_grz_zoo      = zoop_param(list(i))%Cmin_grz_zoo
       data%zoops(i)%num_prey          = zoop_param(list(i))%num_prey
       !Loop through prey variables assigning a target variable and preference factor
       !First sort in decending order of food preferences
       DO j=1,data%zoops(i)%num_prey
          sort_i(j) = j
          Pzoo_prey(j) = zoop_param(list(i))%prey(j)%Pzoo_prey
       ENDDO
       CALL qsort(Pzoo_prey,sort_i,1,data%zoops(i)%num_prey)
       DO j=1,data%zoops(i)%num_prey
          data%zoops(i)%prey(j)%zoop_prey = zoop_param(list(i))%prey(sort_i(data%zoops(i)%num_prey-j+1))%zoop_prey
          data%zoops(i)%prey(j)%Pzoo_prey = zoop_param(list(i))%prey(sort_i(data%zoops(i)%num_prey-j+1))%Pzoo_prey
       ENDDO

       ! Register group as a state variable
       data%id_zoo(i) = aed_define_variable(           &
                              zoop_param(list(i))%zoop_name,       &
                              'mmolC/m**3', 'zooplankton',         &
                              zoop_param(list(i))%zoop_initial,    &
                              minimum=zero_)
       !# GLM4-AED3 patch (zoo_min_mass): min_zoo is kept as the biological floor (no respiration or
       !# mortality at or below it, see aed_calculate_zooplankton), but is no longer the variable's
       !# repair minimum: with repair_state, the clip back up to min_zoo after each small overshoot
       !# created C, N and P (closed lake: +3.7 % total P in 2 years).
    ENDDO
!
    DEALLOCATE(zoop_param)
END SUBROUTINE aed_zooplankton_load_params
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


!###############################################################################
SUBROUTINE aed_define_zooplankton(data, namlst)
!-------------------------------------------------------------------------------
! Initialise the zooplankton biogeochemical model
!
!  Here, the aed_zooplankton namelist is read and te variables exported
!  by the model are registered with AED.
!-------------------------------------------------------------------------------
!ARGUMENTS
   CLASS (aed_zooplankton_data_t),INTENT(inout) :: data
   INTEGER,INTENT(in) :: namlst

!
!LOCALS
   INTEGER  :: status

   INTEGER  :: zoop_i, prey_i, phy_i

!  %% NAMELIST   %%  /aed_zooplankton/
!  %% Last Checked 20/08/2021
   INTEGER  :: num_zoops
   INTEGER  :: the_zoops(MAX_ZOOP_TYPES)

   CHARACTER(len=64)  :: dn_target_variable='' !dissolved nitrogen target variable
   CHARACTER(len=64)  :: pn_target_variable='' !particulate nitrogen target variable
   CHARACTER(len=64)  :: dp_target_variable='' !dissolved phosphorus target variable
   CHARACTER(len=64)  :: pp_target_variable='' !particulate phosphorus target variable
   CHARACTER(len=64)  :: dc_target_variable='' !dissolved carbon target variable
   CHARACTER(len=64)  :: pc_target_variable='' !particulate carbon target variable
   CHARACTER(len=128) :: dbase='aed_zoop_pars.nml'

   LOGICAL  :: simZoopFeedback = .TRUE.
   !# GLM4-AED3 patch (zoo_rest_eggs): resting-egg bank (off by default: output unchanged)
   LOGICAL  :: simEggBank = .FALSE.
   AED_REAL :: egg_initial = 0.5      ! initial egg bank (mmolC/m2 of sediment)
   AED_REAL :: w_egg = 0.01           ! egg deposition velocity (m/d): flux = w_egg*(zoo - min_zoo)
   AED_REAL :: R_hatch = 0.002        ! hatching rate of the egg bank at full cue (/d)
   AED_REAL :: T_hatch = 10.          ! hatching temperature (degC, bottom water)
   AED_REAL :: dT_hatch = 1.          ! width of the temperature cue (degC)
   AED_REAL :: R_egg_loss = 0.00027   ! loss of viability (/d, ~10 yr) -> particulate organic matter
! %% From Module Globals
!  INTEGER  :: diag_level = 10                ! 0 = no diagnostic outputs
!                                             !     except diagnostics required by
!                                             !     state calculations/coupling
!                                             ! 1 = basic diagnostic outputs
!                                             ! 2 = flux rates, and supporitng
!                                             ! 3 = other metrics
!                                             !10 = all debug & checking outputs
!  %% END NAMELIST   %%  /aed_zooplankton/

   NAMELIST /aed_zooplankton/ num_zoops, the_zoops, &
                    dn_target_variable, pn_target_variable, dp_target_variable, &
                    pp_target_variable, dc_target_variable, pc_target_variable, &
                    dbase, simZoopFeedback, diag_level, &
                    simEggBank, egg_initial, w_egg, R_hatch, T_hatch, dT_hatch, R_egg_loss
!-----------------------------------------------------------------------
!BEGIN
   print *,"        aed_zooplankton configuration"

   ! Read the namelist
   read(namlst,nml=aed_zooplankton,iostat=status)
   IF (status /= 0) STOP 'Error reading namelist aed_zooplankton'

    data%num_zoops = 0
    data%simZoopFeedback = simZoopFeedback
   ! Store parameter values in our own derived type
   ! NB: all rates must be provided in values per day,
   ! and are converted in aed_zooplankton_load_params to values per second.
   CALL aed_zooplankton_load_params(data, dbase, num_zoops, the_zoops)


   CALL aed_bio_temp_function(data%num_zoops,            &
                              data%zoops%theta_resp_zoo, &
                              data%zoops%Tstd_zoo,       &
                              data%zoops%Topt_zoo,       &
                              data%zoops%Tmax_zoo,       &
                              data%zoops%aTn,            &
                              data%zoops%bTn,            &
                              data%zoops%kTn,            &
                              data%zoops%zoop_name)


   ! Register link to prey state variables
   DO zoop_i = 1,num_zoops
      phy_i = 0
      DO prey_i = 1,data%zoops(zoop_i)%num_prey
          data%zoops(zoop_i)%id_prey(prey_i) = aed_locate_variable( &
                                       data%zoops(zoop_i)%prey(prey_i)%zoop_prey)
          !If the zooplankton prey is phytoplankton then also register state dependency on
          !internal nitrogen and phosphorus
          IF (data%zoops(zoop_i)%prey(prey_i)%zoop_prey(1:_PHYLEN_).EQ. _PHYMOD_) THEN
              phy_i = phy_i + 1
              data%zoops(zoop_i)%id_phyIN(phy_i) = aed_locate_variable( &
                                       TRIM(data%zoops(zoop_i)%prey(prey_i)%zoop_prey)//'_IN')
              data%zoops(zoop_i)%id_phyIP(phy_i) = aed_locate_variable( &
                                       TRIM(data%zoops(zoop_i)%prey(prey_i)%zoop_prey)//'_IP')

          ENDIF
      ENDDO
   ENDDO

   ! Register link to nutrient pools, if variable names are provided in namelist.
   data%simDNexcr = dn_target_variable .NE. ''
   IF (data%simDNexcr) THEN
     data%id_Nexctarget = aed_locate_variable(dn_target_variable)
   ENDIF
   data%simDPexcr = dp_target_variable .NE. ''
   IF (data%simDPexcr) THEN
     data%id_Pexctarget = aed_locate_variable(dp_target_variable)
   ENDIF
   data%simDCexcr = dc_target_variable .NE. ''
   IF (data%simDCexcr) THEN
     data%id_Cexctarget = aed_locate_variable(dc_target_variable)
   ENDIF

   data%simPNexcr = pn_target_variable .NE. ''
   IF (data%simPNexcr) THEN
     data%id_Nmorttarget = aed_locate_variable(pn_target_variable)
   ENDIF
   data%simPPexcr = pp_target_variable .NE. ''
   IF (data%simPPexcr) THEN
     data%id_Pmorttarget = aed_locate_variable(pp_target_variable)
   ENDIF
   data%simPCexcr = pc_target_variable .NE. ''
   IF (data%simPCexcr) THEN
     data%id_Cmorttarget = aed_locate_variable(pc_target_variable)
   ENDIF

   ! Register diagnostic variables
   data%id_grz  = 0
   data%id_resp = 0
   data%id_mort = 0
   IF (diag_level>0) THEN
      data%id_grz  = aed_define_diag_variable('grz','mmolC/m**3/d', 'net zooplankton grazing')
      data%id_resp = aed_define_diag_variable('resp','mmolC/m**3/d','net zooplankton respiration')
      data%id_mort = aed_define_diag_variable('mort','mmolC/m**3/d','net zooplankton mortality')
   ENDIF

   !# GLM4-AED3 patch (zoo_rest_eggs): resting eggs (ephippia) in the sediment, one sheet variable
   !# per group: made from the biomass above min_zoo in the water over the sediment, hatched back
   !# into that water when the bottom water is warm and oxic, slowly losing viability to POM.
   !# C, N and P are conserved (eggs keep the group's INC_zoo/IPC_zoo).
   data%simEggBank = simEggBank
   data%id_egg = 0
   data%id_egg_prod = 0 ; data%id_egg_hatch = 0 ; data%id_egg_loss = 0
   IF (simEggBank) THEN
      data%w_egg      = w_egg/secs_per_day
      data%R_hatch    = R_hatch/secs_per_day
      data%T_hatch    = T_hatch
      data%dT_hatch   = MAX(dT_hatch, 0.01)
      data%R_egg_loss = R_egg_loss/secs_per_day
      DO zoop_i = 1,data%num_zoops
         data%id_egg(zoop_i) = aed_define_sheet_variable(TRIM(data%zoops(zoop_i)%zoop_name)//'_egg', &
                               'mmolC/m**2', 'zooplankton resting eggs in the sediment',           &
                               egg_initial, minimum=zero_)
      ENDDO
      data%id_egg_prod  = aed_define_sheet_diag_variable('egg_prod', 'mmolC/m**2/d', &
                                                         'resting-egg production (water to sediment)')
      data%id_egg_hatch = aed_define_sheet_diag_variable('egg_hatch','mmolC/m**2/d', &
                                                         'resting-egg hatching (sediment to water)')
      data%id_egg_loss  = aed_define_sheet_diag_variable('egg_loss', 'mmolC/m**2/d', &
                                                         'resting eggs losing viability (to POM)')
   ENDIF

   ! Register environmental dependencies
   data%id_tem = aed_locate_global('temperature')
   data%id_sal = aed_locate_global('salinity')
   data%id_oxy = aed_locate_variable('OXY_oxy')
END SUBROUTINE aed_define_zooplankton
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


!###############################################################################
SUBROUTINE aed_calculate_zooplankton(data,column,layer_idx)
!-------------------------------------------------------------------------------
! Right hand sides of zooplankton biogeochemical model
!-------------------------------------------------------------------------------
!ARGUMENTS
   CLASS (aed_zooplankton_data_t),INTENT(in) :: data
   TYPE (aed_column_t),INTENT(inout) :: column(:)
   INTEGER,INTENT(in) :: layer_idx
!
!LOCALS
   INTEGER            :: zoop_i,prey_i,prey_j,phy_i
   AED_REAL           :: zoo,temp,salinity,oxy !State variables
   AED_REAL           :: prey(MAX_ZOOP_PREY), grazing_prey(MAX_ZOOP_PREY) !Prey state variables
   AED_REAL           :: phy_INcon(MAX_ZOOP_PREY), phy_IPcon(MAX_ZOOP_PREY) !Internal nutrients for phytoplankton
   AED_REAL           :: dn_excr, dp_excr, dc_excr !Excretion state variables
   AED_REAL           :: pon, pop, poc !Mortaility and fecal pellet state variables
   AED_REAL           :: FGrazing_Limitation, f_T, f_Salinity, f_DO
   AED_REAL           :: pref_factor, Ctotal_prey !total concentration of available prey
   AED_REAL           :: food, grazing, respiration, mortality !Growth & decay functions
   AED_REAL           :: grazing_n, grazing_p !Grazing on nutrients
   AED_REAL           :: pon_excr, pop_excr, poc_excr !POM excretion rates
   AED_REAL           :: don_excr, dop_excr, doc_excr, delta_C !DOM excretion rates
   AED_REAL :: delta_C_lim   ! GLM4-AED3 patch (zoo_min_mass)
!
!-------------------------------------------------------------------------------
!BEGIN
   pon = 0.0 ; poc = 0.0 ; pop = 0.0  !## CAB [-Wmaybe-uninitialized]

   ! Retrieve current environmental conditions.
   temp = _STATE_VAR_(data%id_tem)      ! local temperature
   salinity = _STATE_VAR_(data%id_sal)  ! local salinity
   oxy = _STATE_VAR_(data%id_oxy)  ! local oxygen

   ! Retrieve current (local) state variable values.
   IF (data%simDNexcr)  dn_excr = _STATE_VAR_(data%id_Nexctarget)
   IF (data%simDPexcr)  dp_excr = _STATE_VAR_(data%id_Pexctarget)
   IF (data%simDCexcr)  dc_excr = _STATE_VAR_(data%id_Cexctarget)

   IF (data%simPNexcr)  pon = _STATE_VAR_(data%id_Nmorttarget)
   IF (data%simPPexcr)  pop = _STATE_VAR_(data%id_Pmorttarget)
   IF (data%simPCexcr)  poc = _STATE_VAR_(data%id_Cmorttarget)

   DO zoop_i=1,data%num_zoops
      ! Export diagnostic variables
      IF (data%id_grz>0)  _DIAG_VAR_(data%id_grz)  = zero_
      IF (data%id_resp>0) _DIAG_VAR_(data%id_resp) = zero_
      IF (data%id_mort>0) _DIAG_VAR_(data%id_mort) = zero_

      ! Retrieve this zooplankton group
      zoo = _STATE_VAR_(data%id_zoo(zoop_i))
      ! Retrieve prey groups
      Ctotal_prey   = zero_
      DO prey_i=1,data%zoops(zoop_i)%num_prey
         prey(prey_i) = _STATE_VAR_(data%zoops(zoop_i)%id_prey(prey_i))
         Ctotal_prey = Ctotal_prey + prey(prey_i)
      ENDDO

      grazing     = zero_
      respiration = zero_
      mortality   = zero_

      ! Get the grazing limitation function
       fGrazing_Limitation = fPrey_Limitation(data%zoops,zoop_i,Ctotal_prey)

      ! Get the temperature function
       f_T = fTemp_function(1, data%zoops(zoop_i)%Tmax_zoo,       &
                               data%zoops(zoop_i)%Tstd_zoo,       &
                               data%zoops(zoop_i)%theta_grz_zoo,  &
                               data%zoops(zoop_i)%aTn,            &
                               data%zoops(zoop_i)%bTn,            &
                               data%zoops(zoop_i)%kTn, temp)

      ! Get the growth rate (/ s)
      ! grazing is in units of mass consumed/mass zoops/unit time
      grazing = data%zoops(zoop_i)%Rgrz_zoo * fGrazing_Limitation * f_T

      ! Now determine available prey and limit grazing amount to
      ! availability of prey
      ! food is total amount of food in units of mass/unit volume/unit time
      food = grazing * zoo
      IF (Ctotal_prey < data%zoops(zoop_i)%num_prey * data%zoops(zoop_i)%Cmin_grz_zoo ) THEN
         food = zero_
         grazing = zero_
      ELSEIF (food > Ctotal_prey - data%zoops(zoop_i)%num_prey * data%zoops(zoop_i)%Cmin_grz_zoo ) THEN
         food = Ctotal_prey - data%zoops(zoop_i)%num_prey * data%zoops(zoop_i)%Cmin_grz_zoo
         ! zoo can be 0 now that repair no longer lifts it to min_zoo: 0/0 gave NaN (GLM lake_79, 1910)
         IF (zoo > zero_) THEN
            grazing = food / zoo
         ELSE
            grazing = zero_
         ENDIF
      ENDIF


      ! Now determine prey composition based on preference factors and
      ! availability of prey

      ! Prey has been ordered in grazing preference
      ! So take food in order of preference up to availability minus
      !value of minimum residual
      ! grazing_prey is in units of mass consumed/unit volumne/unit time

      DO prey_i = 1,data%zoops(zoop_i)%num_prey
          !Add up preferences for remaining prey
          pref_factor = zero_
          DO prey_j = prey_i,data%zoops(zoop_i)%num_prey
             pref_factor = pref_factor + data%zoops(zoop_i)%prey(prey_j)%Pzoo_prey
          ENDDO
          IF (food * data%zoops(zoop_i)%prey(prey_i)%Pzoo_prey / pref_factor <= &
                        prey(prey_i) - data%zoops(zoop_i)%Cmin_grz_zoo) THEN
             !Take fraction of left over food based on preference factor
             grazing_prey(prey_i) = food * data%zoops(zoop_i)%prey(prey_i)%Pzoo_prey / pref_factor
          ELSEIF (prey(prey_i) > data%zoops(zoop_i)%Cmin_grz_zoo) THEN
             grazing_prey(prey_i) = prey(prey_i) - data%zoops(zoop_i)%Cmin_grz_zoo
          ELSE
             grazing_prey(prey_i) = zero_
          ENDIF
          !Food remaining after grazing from current prey
          food = food - grazing_prey(prey_i)
      ENDDO

      ! Now determine nutrient composition of food based on prey type
      ! At this stage only the AED model state variables have multiple
      ! nutrients (C,N&P) so assume all others have a single nutrient
      ! and thus not need to calculate nutrient excretion as is taken
      ! care of in the respiration term.  22/12/2011
      ! grazing_n is in units of mass N consumed/unit volume/unit time
      ! grazing_p is in units of mass P consumed/unit volume/unit time

      grazing_n = zero_
      grazing_p = zero_
      phy_i = 0
      DO prey_i = 1,data%zoops(zoop_i)%num_prey
         IF (data%zoops(zoop_i)%prey(prey_i)%zoop_prey .EQ. _OGMPOC_) THEN
            IF (poc > zero_) THEN
                grazing_n = grazing_n + grazing_prey(prey_i) * pon/poc
                grazing_p = grazing_p + grazing_prey(prey_i) * pop/poc
            ELSE
                grazing_n = zero_
                grazing_p = zero_
            ENDIF
         ELSEIF (data%zoops(zoop_i)%prey(prey_i)%zoop_prey(1:_PHYLEN_).EQ. _PHYMOD_) THEN
            phy_i = phy_i + 1
            phy_INcon(phy_i) = _STATE_VAR_(data%zoops(zoop_i)%id_phyIN(phy_i))
            phy_IPcon(phy_i) = _STATE_VAR_(data%zoops(zoop_i)%id_phyIP(phy_i))
            !# GLM4-AED3 patch (zoop_prey_nutrient_units): PHY_*_IN/_IP are mmol N/P m-3 (aed_phytoplankton),
            !# as is grazing_n/_p; the /14 and /31 (mg -> mmol) lost 13/14 of the grazed N and 30/31 of the P
            grazing_n = grazing_n + grazing_prey(prey_i) / prey(prey_i) * phy_INcon(phy_i)
            grazing_p = grazing_p + grazing_prey(prey_i) / prey(prey_i) * phy_IPcon(phy_i)
         ELSEIF (data%zoops(zoop_i)%prey(prey_i)%zoop_prey(1:15).EQ.'aed_zooplankton') THEN
            grazing_n = grazing_n + grazing_prey(prey_i) * data%zoops(zoop_i)%INC_zoo
            grazing_p = grazing_p + grazing_prey(prey_i) * data%zoops(zoop_i)%IPC_zoo
         ENDIF
      ENDDO


      ! Get the salinity limitation.
      f_Salinity = fSalinity_Limitation(data%zoops,zoop_i,salinity)
      f_DO = 1.
      IF (oxy<data%zoops(zoop_i)%DOmin_zoo) THEN
        f_DO = 1.+((data%zoops(zoop_i)%DOmin_zoo-oxy)/ data%zoops(zoop_i)%DOmin_zoo )
      ENDIF
      f_T = data%zoops(zoop_i)%theta_grz_zoo**(temp-20.)



      ! Get the respiration rate (/ s)
      respiration = data%zoops(zoop_i)%Rresp_zoo * f_T * f_Salinity

      ! Get the mortality rate (/ s)

      mortality = data%zoops(zoop_i)%Rmort_zoo * f_T * f_DO

      ! Don't excrete or die if we are at the min biomass otherwise we have a
      ! mass conservation leak in the C mass balance
      IF (zoo <= data%zoops(zoop_i)%min_zoo) THEN
        respiration = zero_
        mortality = zero_
      ENDIF

      ! Now we know the rates of carbon consumption and excretion,
      ! calculate rates of n & p excretion to maintain internal
      ! nutrient stores
      ! Calculate excretion of particulate organic matter - Units mmol/s
      poc_excr = ((1 - data%zoops(zoop_i)%fassim_zoo) * grazing + &
               (1 - data%zoops(zoop_i)%ffecal_sed) * data%zoops(zoop_i)%ffecal_zoo * respiration +  &
                                                        mortality) * zoo
      pon_excr = (1 - data%zoops(zoop_i)%fassim_zoo) * grazing_n  + &
               ((1 - data%zoops(zoop_i)%ffecal_sed) * data%zoops(zoop_i)%ffecal_zoo * respiration + &
                              mortality) * data%zoops(zoop_i)%INC_zoo * zoo
      pop_excr = (1 - data%zoops(zoop_i)%fassim_zoo) * grazing_p + &
               ((1 - data%zoops(zoop_i)%ffecal_sed) * data%zoops(zoop_i)%ffecal_zoo * respiration + &
                              mortality) * data%zoops(zoop_i)%IPC_zoo * zoo


      ! Calculate rate of change of zooplankton carbon (mmolC/s)
      delta_C = (data%zoops(zoop_i)%fassim_zoo * grazing - respiration - mortality) * zoo

      ! Calculate nutrient excretion require to balance internal nutrient store
      ! Note - pon_excr includes loss due to messy feeding so no need to include
      !        assimilation fraction on grazing_n & grazing_p
      don_excr = grazing_n - pon_excr - delta_C * data%zoops(zoop_i)%INC_zoo
      dop_excr = grazing_p - pop_excr - delta_C * data%zoops(zoop_i)%IPC_zoo

      !# GLM4-AED3 patch (zoo_min_mass): growth is limited by whichever of C, N and P allows the
      !# least zooplankton carbon at the fixed INC_zoo/IPC_zoo; the surplus carbon is excreted as DOC and
      !# the surplus N and P as DON/DOP, so every excretion is >= 0. The original branches compared
      !# INC*(N gain) - delta_C with IPC*(P gain) - delta_C (multiplying where the C equivalent divides),
      !# so they could pick the less limiting nutrient; the other excretion then went negative, drawing
      !# DON/DOP below zero, and repair_state created mass.
      doc_excr = zero_
      IF (don_excr < zero_ .OR. dop_excr < zero_) THEN
         delta_C_lim = MIN(delta_C, (grazing_n - pon_excr) / data%zoops(zoop_i)%INC_zoo, &
                                    (grazing_p - pop_excr) / data%zoops(zoop_i)%IPC_zoo)
         doc_excr = delta_C - delta_C_lim
         delta_C  = delta_C_lim
         don_excr = MAX(zero_, grazing_n - pon_excr - delta_C * data%zoops(zoop_i)%INC_zoo)
         dop_excr = MAX(zero_, grazing_p - pop_excr - delta_C * data%zoops(zoop_i)%IPC_zoo)
      ENDIF

      !write(*,"(4X,'limitations (f_T,f_Salinity): ',2F8.2)")f_T,f_Salinity
      !write(*,"(4X,'sources/sinks (grazing,respiration,mortaility): ',3F8.2)")grazing,excretion,mortality


      ! SET TEMPORAL DERIVATIVES FOR ODE SOLVER

      ! Zooplankton production / losses in mmolC/s

      !# GLM4-AED3 patch (zoo_min_mass): grow by delta_C, i.e. net of the carbon excreted as DOC
      !# (doc_excr) when food N or P is short. It added the unreduced growth, so the doc_excr carbon was
      !# counted twice (zooplankton + DOC) and the zooplankton N and P (INC/IPC_zoo * zoo) of that growth
      !# came from nowhere (closed lake, P-limited: +8 % total P in 100 days).
      _FLUX_VAR_(data%id_zoo(zoop_i)) = _FLUX_VAR_(data%id_zoo(zoop_i)) + delta_C

      IF( data%simZoopFeedback ) THEN
         ! Now take food grazed by zooplankton from food pools in mmolC/s
         phy_i = 0
         DO prey_i = 1,data%zoops(zoop_i)%num_prey
            _FLUX_VAR_(data%zoops(zoop_i)%id_prey(prey_i)) =                         &
                       _FLUX_VAR_(data%zoops(zoop_i)%id_prey(prey_i)) +              &
                       ( -1.0 * grazing_prey(prey_i))
            IF (data%zoops(zoop_i)%prey(prey_i)%zoop_prey .EQ. _OGMPOC_) THEN
               IF (poc > zero_) THEN
                  _FLUX_VAR_(data%id_Nmorttarget) =     &
                          _FLUX_VAR_(data%id_Nmorttarget) + ( -1.0 * grazing_prey(prey_i) * pon/poc)
                  _FLUX_VAR_(data%id_Pmorttarget) =     &
                          _FLUX_VAR_(data%id_Pmorttarget) + ( -1.0 * grazing_prey(prey_i) * pop/poc)
               ENDIF
            ELSEIF (data%zoops(zoop_i)%prey(prey_i)%zoop_prey(1:_PHYLEN_).EQ. _PHYMOD_) THEN
               phy_i = phy_i + 1
               _FLUX_VAR_(data%zoops(zoop_i)%id_phyIN(phy_i)) =                      &
                      _FLUX_VAR_(data%zoops(zoop_i)%id_phyIN(phy_i)) +               &
                      ( -1.0 * grazing_prey(prey_i) / prey(prey_i) * phy_INcon(phy_i))
               _FLUX_VAR_(data%zoops(zoop_i)%id_phyIP(phy_i)) =                      &
                      _FLUX_VAR_(data%zoops(zoop_i)%id_phyIP(phy_i)) +               &
                       ( -1.0 * grazing_prey(prey_i) / prey(prey_i) * phy_IPcon(phy_i))
            ENDIF
         ENDDO


         ! Now manage excretion contributions to DOM
         IF (data%simDCexcr) THEN
            _FLUX_VAR_(data%id_Cexctarget) = _FLUX_VAR_(data%id_Cexctarget) +     &
                        (data%zoops(zoop_i)%fexcr_zoo * respiration * zoo + doc_excr)
         ENDIF
         IF (data%simDNexcr) THEN
            _FLUX_VAR_(data%id_Nexctarget) = _FLUX_VAR_(data%id_Nexctarget) + (don_excr)
         ENDIF
         IF (data%simDPexcr) THEN
            _FLUX_VAR_(data%id_Pexctarget) = _FLUX_VAR_(data%id_Pexctarget) + (dop_excr)
         ENDIF

         ! Now manage messy feeding, fecal pellets and mortality contributions to POM
         IF (data%simPCexcr) THEN
            _FLUX_VAR_(data%id_Cmorttarget) = _FLUX_VAR_(data%id_Cmorttarget) + ( poc_excr)
         ENDIF
         IF (data%simPNexcr) THEN
            _FLUX_VAR_(data%id_Nmorttarget) = _FLUX_VAR_(data%id_Nmorttarget) + ( pon_excr)
         ENDIF
         IF (data%simPPexcr) THEN
            _FLUX_VAR_(data%id_Pmorttarget) = _FLUX_VAR_(data%id_Pmorttarget) + ( pop_excr)
         ENDIF
      ENDIF

      ! Export diagnostic variables
      IF (data%id_grz>0)  _DIAG_VAR_(data%id_grz)  = _DIAG_VAR_(data%id_grz)  + zoo*grazing
      IF (data%id_resp>0) _DIAG_VAR_(data%id_resp) = _DIAG_VAR_(data%id_resp) + zoo*respiration
      IF (data%id_mort>0) _DIAG_VAR_(data%id_mort) = _DIAG_VAR_(data%id_mort) + zoo*mortality
   ENDDO

   ! Export diagnostic variables
   IF (data%id_grz>0)  _DIAG_VAR_(data%id_grz)  = _DIAG_VAR_(data%id_grz)  * secs_per_day
   IF (data%id_resp>0) _DIAG_VAR_(data%id_resp) = _DIAG_VAR_(data%id_resp) * secs_per_day
   IF (data%id_mort>0) _DIAG_VAR_(data%id_mort) = _DIAG_VAR_(data%id_mort) * secs_per_day
END SUBROUTINE aed_calculate_zooplankton
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


!###############################################################################
SUBROUTINE aed_calculate_benthic_zooplankton(data,column,layer_idx)
!-------------------------------------------------------------------------------
! GLM4-AED3 patch (zoo_rest_eggs): resting-egg bank of each zooplankton group.
! Units per sediment area (mmolC/m2/s); the host spreads the water fluxes over the
! water in contact with the sediment (zone). Egg-bank balance after Caceres (1997, PNAS
! 94:9171): production, hatching, loss of viability. Hatching cues: temperature
! (Vandekerkhove et al. 2005, Freshw. Biol. 50:96) and oxygen in the bottom water.
!   production P = w_egg * MAX(0, zoo - min_zoo)          (eggs sink to the sediment)
!   hatching   H = R_hatch * f_T * f_O * egg,  f_T = (1 + tanh((T - T_hatch)/dT_hatch))/2,
!                                              f_O = MIN(1, oxy/DOmin_zoo)
!   loss       L = R_egg_loss * egg                     (to POC, PON, POP)
!   d egg/dt = P - H - L ;  zooplankton in the water over the sediment: + H - P
!-------------------------------------------------------------------------------
!ARGUMENTS
   CLASS (aed_zooplankton_data_t),INTENT(in) :: data
   TYPE (aed_column_t),INTENT(inout) :: column(:)
   INTEGER,INTENT(in) :: layer_idx
!
!LOCALS
   INTEGER  :: zoop_i
   AED_REAL :: zoo, egg, temp, oxy, f_T, f_O
   AED_REAL :: prod, hatch, loss, sum_prod, sum_hatch, sum_loss
!
!-------------------------------------------------------------------------------
!BEGIN
   IF (.NOT. data%simEggBank) RETURN

   temp = _STATE_VAR_(data%id_tem)
   oxy  = _STATE_VAR_(data%id_oxy)
   sum_prod = zero_ ; sum_hatch = zero_ ; sum_loss = zero_

   DO zoop_i=1,data%num_zoops
      zoo = _STATE_VAR_(data%id_zoo(zoop_i))
      egg = MAX(zero_, _STATE_VAR_S_(data%id_egg(zoop_i)))

      f_T = 0.5 * (one_ + TANH((temp - data%T_hatch) / data%dT_hatch))
      f_O = one_
      IF (data%zoops(zoop_i)%DOmin_zoo > zero_) &
         f_O = MIN(one_, MAX(zero_, oxy / data%zoops(zoop_i)%DOmin_zoo))

      prod  = data%w_egg * MAX(zero_, zoo - data%zoops(zoop_i)%min_zoo)
      hatch = data%R_hatch * f_T * f_O * egg
      loss  = data%R_egg_loss * egg

      _FLUX_VAR_B_(data%id_egg(zoop_i)) = _FLUX_VAR_B_(data%id_egg(zoop_i)) + prod - hatch - loss
      _FLUX_VAR_(data%id_zoo(zoop_i))   = _FLUX_VAR_(data%id_zoo(zoop_i)) + hatch - prod

      ! eggs that lose viability become particulate organic matter (if linked; otherwise buried)
      IF (data%simPCexcr) _FLUX_VAR_(data%id_Cmorttarget) = _FLUX_VAR_(data%id_Cmorttarget) + loss
      IF (data%simPNexcr) _FLUX_VAR_(data%id_Nmorttarget) = _FLUX_VAR_(data%id_Nmorttarget) &
                                                          + loss * data%zoops(zoop_i)%INC_zoo
      IF (data%simPPexcr) _FLUX_VAR_(data%id_Pmorttarget) = _FLUX_VAR_(data%id_Pmorttarget) &
                                                          + loss * data%zoops(zoop_i)%IPC_zoo
      sum_prod = sum_prod + prod ; sum_hatch = sum_hatch + hatch ; sum_loss = sum_loss + loss
   ENDDO

   IF (data%id_egg_prod  > 0) _DIAG_VAR_S_(data%id_egg_prod)  = sum_prod  * secs_per_day
   IF (data%id_egg_hatch > 0) _DIAG_VAR_S_(data%id_egg_hatch) = sum_hatch * secs_per_day
   IF (data%id_egg_loss  > 0) _DIAG_VAR_S_(data%id_egg_loss)  = sum_loss  * secs_per_day
END SUBROUTINE aed_calculate_benthic_zooplankton
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


END MODULE aed_zooplankton
