! This file is part of MPTRAC.
!
! MPTRAC is free software: you can redistribute it and/or modify it
! under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! MPTRAC is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with MPTRAC. If not, see <http://www.gnu.org/licenses/>.
!
! Copyright (C) 2013-2026 Forschungszentrum Juelich GmbH

! Reference application for the MPTRAC Fortran wrapper. It follows the
! model workflow of trac.c using the interoperable Fortran interfaces.

PROGRAM trac_fortran

  USE mptrac_struct
  USE mptrac_func
  USE iso_fortran_env
  USE iso_c_binding
  USE ieee_arithmetic, ONLY: ieee_is_finite
#ifdef MPI
  USE mpi
#endif

  IMPLICIT NONE

  CHARACTER(len=length) :: arg, arg_dirlist, arg_ctl, arg_atm
  CHARACTER(len=length+1) :: dirname
  CHARACTER(len=2*length) :: filename_ctl, filename_atm
  INTEGER(c_int) :: argc, ntask = -1, read_atm_status
  TYPE(ctl_t), POINTER :: ctlp
  TYPE(cache_t), POINTER :: cachep
  TYPE(atm_t), POINTER :: atmp
  TYPE(depo_t), POINTER :: depop
  TYPE(clim_t), POINTER :: climp
  TYPE(met_t), POINTER :: met0p, met1p
  TYPE(dd_t), POINTER :: ddp
  REAL(real64) :: t, dt_rec, spacing, dx, dy
  TYPE(c_ptr), ALLOCATABLE, DIMENSION(:) :: argv_ptrs
  CHARACTER(kind=c_char,len=length+1), ALLOCATABLE, DIMENSION(:), TARGET :: c_args
  INTEGER :: i, arglen, stat, dirunit, rank = 0, size = 1
#ifdef MPI
  INTEGER :: ierr
#endif

#ifdef MPI
  CALL MPI_Init(ierr)
  CALL MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  CALL MPI_Comm_size(MPI_COMM_WORLD, size, ierr)
#endif

  ! Check arguments and build null-terminated copies for the C interface.
  argc = command_argument_count()

  IF (argc < 3) THEN
     CALL fatal("Usage: trac_fortran <dirlist> <ctl> <atm_in> [KEY VALUE ...]")
  ENDIF

  ALLOCATE(c_args(0:argc), argv_ptrs(0:argc))

  DO i = 0, argc
     CALL get_command_argument(i, LENGTH=arglen, STATUS=stat)
     IF (stat /= 0 .OR. arglen < 1) CALL fatal("Empty or unavailable command-line argument")
     IF (arglen > length) CALL fatal("Overlong command-line argument")
     CALL get_command_argument(i, VALUE=arg, STATUS=stat)
     IF (stat /= 0 .OR. LEN_TRIM(arg) == 0) CALL fatal("Invalid command-line argument")
     c_args(i) = arg(1:arglen)//c_null_char
     argv_ptrs(i) = c_loc(c_args(i))
     IF (i == 1) arg_dirlist = arg
     IF (i == 2) arg_ctl = arg
     IF (i == 3) arg_atm = arg
  ENDDO

  ! Open directory list...
  OPEN(NEWUNIT=dirunit, FILE=TRIM(arg_dirlist), STATUS='old', ACTION='read', IOSTAT=stat)
  IF (stat /= 0) CALL fatal("Cannot open directory list: "//TRIM(arg_dirlist))

  NULLIFY(ctlp, cachep, climp, met0p, met1p, atmp, depop, ddp)

  ! Loop over directories and distribute tasks across MPI ranks.
  DO
     READ(dirunit,'(a)', IOSTAT=stat) dirname
     IF (stat == iostat_end) EXIT
     IF (stat /= 0) CALL fatal("Cannot read directory list: "//TRIM(arg_dirlist))
     IF (LEN_TRIM(dirname) == 0 .OR. LEN_TRIM(dirname) >= length) THEN
        CALL fatal("Empty or overlong directory in list: "//TRIM(arg_dirlist))
     ENDIF

     ntask = ntask + 1
     IF (MOD(ntask, size) /= rank) CYCLE

     IF (LEN_TRIM(dirname) + 1 + LEN_TRIM(arg_ctl) >= 2*length .OR. &
          LEN_TRIM(dirname) + 1 + LEN_TRIM(arg_atm) >= 2*length) THEN
        CALL fatal("Combined input path is too long: "//TRIM(dirname))
     ENDIF
     filename_ctl = TRIM(dirname)//"/"//TRIM(arg_ctl)
     filename_atm = TRIM(dirname)//"/"//TRIM(arg_atm)

     ! Allocate memory...
     CALL mptrac_alloc(ctlp, cachep, climp, met0p, met1p, atmp, depop, ddp)

     ! Read control parameters...
     CALL mptrac_read_ctl(TRIM(filename_ctl)//c_null_char, argc + 1, argv_ptrs, ctlp)
     ctlp%dd_supported = 1

     ! Read climatological data...
     CALL mptrac_read_clim(ctlp, climp)

     ! Read atmospheric data...
     read_atm_status = mptrac_read_atm(TRIM(filename_atm)//c_null_char, ctlp, atmp)
     IF (read_atm_status == 0) THEN
        CALL fatal("Cannot open atmospheric input: "//TRIM(filename_atm))
     ENDIF

     ! Initialize MPTRAC...
     CALL mptrac_init(ctlp, cachep, climp, atmp, depop, ntask)

     ! Set start time...
     t = ctlp%t_start

     ! Loop over time steps...
     DO WHILE (ctlp%direction * (t - ctlp%t_stop) < ctlp%dt_mod)

        ! Adjust length of final time step...
        IF (ctlp%direction * (t - ctlp%t_stop) > 0) THEN
           t = ctlp%t_stop
        ENDIF

        ! Get meteo data...
        CALL mptrac_get_met(ctlp, climp, t, met0p, met1p, ddp)

        ! Recommend a time step from horizontal grid spacing at the start.
        IF (t == ctlp%t_start) THEN
           dt_rec = 0
           IF (met0p%coord_type == 0) THEN
              IF (met0p%nx >= 2) dt_rec = ABS(met0p%lon(2) - met0p%lon(1)) * 111132. / 150.
           ELSE IF (met0p%nx >= 2 .AND. met0p%ny >= 2) THEN
              spacing = HUGE(spacing)
              DO i = 2, met0p%nx
                 dx = ABS(met0p%lon(i) - met0p%lon(i-1))
                 IF (.NOT. ieee_is_finite(dx) .OR. dx <= 0) THEN
                    spacing = 0
                    EXIT
                 ENDIF
                 spacing = MIN(spacing, dx)
              ENDDO
              IF (spacing > 0) THEN
                 DO i = 2, met0p%ny
                    dy = ABS(met0p%lat(i) - met0p%lat(i-1))
                    IF (.NOT. ieee_is_finite(dy) .OR. dy <= 0) THEN
                       spacing = 0
                       EXIT
                    ENDIF
                    spacing = MIN(spacing, dy)
                 ENDDO
              ENDIF
              dt_rec = spacing / 50.
           ENDIF
           IF (.NOT. ieee_is_finite(dt_rec) .OR. dt_rec <= 0) THEN
              WRITE(*,*) "Cannot recommend DT_MOD: invalid horizontal meteo grid spacing!"
           ELSE IF (ctlp%dt_mod > dt_rec) THEN
              WRITE(*,*) "DT_MOD=", ctlp%dt_mod, " s may be too large; recommended maximum is ", dt_rec, " s."
           ENDIF
        ENDIF

#ifdef DD
        IF (t == ctlp%t_start .AND. ctlp%dd /= 0) CALL dd_init(ctlp, ddp, atmp)
#else
        IF (ctlp%dd /= 0 .OR. ctlp%dd_subdomains_zonal * ctlp%dd_subdomains_meridional > 1) THEN
           CALL fatal("Model configured for domain decomposition, but not compiled for it!")
        ENDIF
#endif

        ! Run a single time step...
        CALL mptrac_run_timestep(ctlp, cachep, climp, met0p, met1p, atmp, depop, t, ddp)

        ! Write output...
        CALL mptrac_write_output(TRIM(dirname)//c_null_char, ctlp, met0p, met1p, atmp, depop, t)

        ! Set time...
        t = t + ctlp%direction * ctlp%dt_mod

     END DO

     ! Free memory...
     CALL mptrac_free(ctlp, cachep, climp, met0p, met1p, atmp, depop, ddp)
     NULLIFY(ctlp, cachep, climp, met0p, met1p, atmp, depop, ddp)

  END DO
  CLOSE(dirunit, IOSTAT=stat)
  IF (stat /= 0) CALL fatal("Cannot close directory list: "//TRIM(arg_dirlist))
#ifdef MPI
  CALL MPI_Finalize(ierr)
#endif

CONTAINS

  SUBROUTINE fatal(message)
    CHARACTER(len=*), INTENT(in) :: message

    WRITE(error_unit,'(a)') "Error: "//message
#ifdef MPI
    CALL MPI_Abort(MPI_COMM_WORLD, 1, ierr)
#endif
    STOP 1
  END SUBROUTINE fatal

END PROGRAM trac_fortran
