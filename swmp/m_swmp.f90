!
!   This file is part of swmp.
!   Copyright (C) 2023 CSIRO
!
!   swmp is free software: you can redistribute it and/or modify
!   it under the terms of the GNU General Public License as published by
!   the Free Software Foundation, either version 3 of the License, or
!   (at your option) any later version.
!
!   mps is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!   GNU General Public License for more details.
!
!   You should have received a copy of the GNU General Public License
!   along with swmp. If not, see <http://www.gnu.org/licenses/>.
!
!   You may contact the author by:
!       e-mail:  juerg.hauser@csiro.au
!
! * m_solver *
!
! Fortran modules to access functionality provided by command line executables 
! from Python
!
!   This file is part of swmp.
!   Copyright (C) 2023 CSIRO
!
!   swmp is free software: you can redistribute it and/or modify
!   it under the terms of the GNU General Public License as published by
!   the Free Software Foundation, either version 3 of the License, or
!   (at your option) any later version.
!
!   mps is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!   GNU General Public License for more details.
!
!   You should have received a copy of the GNU General Public License
!   along with mps. If not, see <http://www.gnu.org/licenses/>.
!
!   You may contact the author by:
!       e-mail:  juerg.hauser@csiro.au
!

module modgen

   use my_functions
   use my_types
   use m_inout

   use iso_c_binding

   implicit none
   type(scalar_field_2d) :: vel
   type(scalar_field_2d) :: cov
   type(scalar_field_2d)	:: ani
   type(gen2dv_conf)     :: conf
   type(list_ind_val)    :: spikes

contains

   subroutine read_conf(fn_ptr,fn_ptr_length)bind(c,name="gen2dv_read_conf")
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str

      ! local variables
      character(15)      :: ifn_vmod
      integer            :: i,j,k
      integer,pointer :: recsel(:)

      call c_f_pointer(fn_ptr, fn_str)
      call read_gen2dv_conf(fn_str,conf,spikes)


   end subroutine read_conf

   subroutine generate() bind(c,name="gen2dv_run")


      real(kind=dbl)::chvp,chvp1,chvp2
      integer ::vusp1,vusp2,vusp1o,vusp2o
      integer i,j


      vel%x0=conf%x0;vel%y0=conf%y0
      vel%nx=conf%nx;vel%ny=conf%ny
      vel%dx=conf%dx;vel%dy=conf%dy
      vel%cn=conf%cn
      allocate(vel%val(vel%nx+vel%cn*2,vel%ny+vel%cn*2))
      vel%val=conf%vbg

      ! add checkerboard pattern if required
      if (conf%do_cebo==1) then
         chvp1=conf%cebo_pert
         chvp2=conf%cebo_pert
         chvp=conf%cebo_pert
         vusp1=-1
         vusp2=-1

         do i=1,vel%nx+vel%cn*2
            if (mod(i,conf%cebo_size)==0) then
               chvp1=-chvp1
               if (conf%cebo_spac==1) then
                  if(vusp1.EQ.0)THEN
                     if(vusp1o.EQ.-1)THEN
                        vusp1=1
                     else
                        vusp1=-1
                     end if
                  else
                     vusp1o=vusp1
                     vusp1=0
                  end if
               end if
            end if
            chvp2=chvp1
            vusp2=1
            vusp2o=1

            do j=1,vel%ny+vel%cn*2
               if(MOD(j,conf%cebo_size).EQ.0)THEN
                  chvp2=-chvp2
                  if(conf%cebo_spac.EQ.1)THEN
                     if(vusp2.EQ.0)THEN
                        if(vusp2o.EQ.-1)THEN
                           vusp2=1
                        else
                           vusp2=-1
                        end if
                     else
                        vusp2o=vusp2
                        vusp2=0
                     end if
                  end if
               end if
               chvp=chvp2
               vel%val(i,j)=vel%val(i,j)+vusp1*vusp2*chvp
            end do
         end do
      end if

      ! random perturbations
      if (conf%do_rand==1) then
         do i=1,vel%nx+vel%cn*2
            do j=1,vel%ny+vel%cn*2
               vel%val(i,j)= vel%val(i,j)+gasdev(conf%rseed)*conf%stadev
            end do
         end do
      end if

      ! apply spikes
      do i=1,spikes%n
         vel%val(spikes%ind(i,1),spikes%ind(i,2))=vel%val(spikes%ind(i,1),&
            spikes%ind(i,2))+spikes%val(i)
      end do

      ! write the output to the file
      call write_scalar_field_2d(vel,conf%ofn_velmod)
      call deallocate_scalar_field_2d(vel)


      ! generate uncertainty field (model covariance) if required
      if (conf%do_modcov==1) then
         cov%x0=conf%x0;cov%y0=conf%y0
         cov%nx=conf%nx;cov%ny=conf%ny
         cov%dx=conf%dx;cov%dy=conf%dy
         cov%cn=conf%cn
         allocate(cov%val(cov%nx+cov%cn*2,cov%ny+cov%cn*2))
         cov%val=conf%covbg
         call write_scalar_field_2d(cov,conf%ofn_modcov)
      end if



   end subroutine generate

end module modgen

module pred2obs


   use my_types
   use my_functions
   use m_inout
   use iso_c_binding

   implicit none


   type(creobs_conf)       :: conf
   type(predicted_arrivals) :: pred
   type(observed_arrivals)  :: obs


contains
   subroutine read_conf(fn_ptr,fn_ptr_length)bind(c,name="creobs_read_conf")
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str

      call c_f_pointer(fn_ptr, fn_str)

      call read_creobs_conf(fn_str,conf)

   end subroutine read_conf

   subroutine create() bind(c,name="creobs_run")

      integer :: i,j

      ! load necessary files
      call read_predicted_arrivals(pred,conf%ifn_traveltimes)

      ! copy pred into obs
      obs%n=pred%n
      allocate(obs%sou(obs%n))
      allocate(obs%rec(obs%n))
      allocate(obs%arn(obs%n))
      allocate(obs%art(obs%n))
      allocate(obs%azi(obs%n))

      allocate(obs%unc(obs%n))

      obs%sou=pred%sou
      obs%rec=pred%rec
      obs%arn=pred%arn
      obs%art=pred%art
      obs%azi=pred%azi

      ! add random nois to the arrivla times

      if (conf%do_ran==1) then
         do i=1,obs%n
            obs%art(i)=pred%art(i)+gasdev(conf%rseed)*conf%stdev
         end do
      end if

      obs%unc=conf%unc

      call write_observed_arrivals(obs,conf%ofn_traveltimes)

      call deallocate_predicted_arrivals(pred)
      call deallocate_observed_arrivals(obs)


   end subroutine create

end module pred2obs




module rat


   use my_types
   use my_constants
   use my_functions

   use m_inout
   use m_solver
   use m_arrivals
   use m_wavefronts
   use m_error
   use iso_c_binding

   implicit none

! Data stuctures required for forward problem:
   type(scalar_field_2d)     :: vmod
   type(scalar_field_2d)     :: resavmod
   type(receivers)           :: recs
   type(receiver_mode)       :: recmode
   type(wavefront_container) :: wafc
   type(sources)             :: sous
   type(rat_conf)            :: conf
   type(node),pointer        :: head=>null()
   type(node),pointer        :: tail=>null()

! Data stuctures required for inverse problem:
   type(observed_arrivals):: obs
   type(predicted_arrivals):: pred
   type(crs_matrix):: jac


! internal files to no longer rely on i/o to disk thus allowing parallelism
! https://docs.oracle.com/cd/E19957-01/805-4939/6j4m0vnc2/index.html#:~:text=An%20internal%20file%20is%20a,array%20element%20is%20a%20record.
! https://www.scivision.dev/fortran-character-allocatable/

  character(:), allocatable :: char_arrivals    
  character(:), allocatable :: char_wavefronts   
  character(:), allocatable :: char_raypaths  
  character(:), allocatable :: char_frechet_hdr 
  character(:), allocatable :: char_frechet_mat 
  character(:), allocatable :: char_frechet_rai 


contains

   subroutine read_conf(fn_ptr,fn_ptr_length)bind(c,name="rat_read_conf")
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str

      ! local variables
      character(15)      :: ifn_vmod
      integer            :: i,j,k
      integer,pointer :: recsel(:)

      call c_f_pointer(fn_ptr, fn_str)
      call read_rat_conf(fn_str,sous,recs,recmode,wafc,vmod,conf)
   end subroutine read_conf


   function forward() result(status) bind(c,name="forward")
      ! Execute wavefront tracking for all sources (sequential loop)
      !
      ! This function provides backward compatibility with the original
      ! interface. It loops over all sources sequentially, calling
      ! forward_single_source() for each one.
      !
      ! For parallel execution, use forward_single_source() directly
      ! from Python with a ProcessPoolExecutor.
      !
      ! Returns:
      !   status - 0 on success, negative on error

      implicit none
      integer(c_int) :: status
      integer :: h, ret

      status = SWMP_SUCCESS

      ! Setup frechet matrix files if needed
      if (conf%do_frechet == 1) then
         call setup_frechet_matrix_files(vmod, conf)
      end if

      ! Loop over all sources
      do h=1, sous%nn
         ! Call single-source function
         ret = forward_single_source(h)
         if (ret /= 0) then
            status = ret
            return
         end if

         ! Optional file output for backward compatibility
         ! Python users can disable this with set_enable_file_output(0)
         if (conf%enable_file_output == 1) then
            call write_wavefronts(wafc, conf)

            if (conf%out_rays > 0) then
               call write_raypaths(recs, conf)
            end if

            call write_arrival_data(recs, conf%ofn_arrivals, conf%sid, conf%do_rays, conf%wt%mode)
         end if
      end do

      ! Write summary
      call write_rat_summary(vmod, conf, recs)

   end function forward

   subroutine resample_model(nry,nrx)bind(c,name="resample_model")

      integer(kind=c_int),intent(in),value :: nrx
      integer(kind=c_int),intent(in),value :: nry

      real(kind=dbl) :: f,x,y
      integer :: i,j

      resavmod%x0=vmod%x0;resavmod%y0=vmod%y0
      resavmod%nx=nrx*(vmod%nx-1)+1;resavmod%ny=nry*(vmod%ny-1)+1
      resavmod%dx=((vmod%nx-1)*vmod%dx)/(resavmod%nx-1)
      resavmod%dy=((vmod%ny-1)*vmod%dy)/(resavmod%ny-1)
      resavmod%cn=vmod%cn

      if (associated(resavmod%val)) then
         deallocate(resavmod%val)
         nullify(resavmod%val)
      end if

      allocate(resavmod%val(resavmod%nx+resavmod%cn*2,resavmod%ny+resavmod%cn*2))

      do i=1+resavmod%cn,resavmod%nx+resavmod%cn
         do j=1+resavmod%cn,resavmod%ny+resavmod%cn
            x=(i-1-resavmod%cn)*resavmod%dx+resavmod%x0
            y=(j-1-resavmod%cn)*resavmod%dy+resavmod%y0
            call cubic_bspline_interp_val(vmod,x,y,f)
            resavmod%val(i,j)=f
         end do
      end do

   end subroutine resample_model

   !---------------------------------------------------------------------------!

   function forward_single_source(source_id) result(status) bind(c, name="forward_single_source")
      ! Execute wavefront tracking for a single source
      !
      ! This function is designed for parallel execution. Each worker process
      ! calls this with a different source_id. Results remain in module-level
      ! variables (recs, wafc) for retrieval via get_*_from_memory() functions.
      !
      ! Parameters:
      !   source_id (in) - source index (1-based)
      !
      ! Returns:
      !   status - 0 on success, negative on error

      implicit none
      integer(c_int), intent(in), value :: source_id
      integer(c_int) :: status

      ! local variables
      integer :: sid, i

      status = SWMP_SUCCESS
      sid = source_id

      ! Validate source ID
      if (sid < 1 .or. sid > sous%nn) then
         call set_error(SWMP_ERROR_INVALID_PARAM, "Source ID out of range")
         status = SWMP_ERROR_INVALID_PARAM
         return
      end if

      ! Make room for maxit wavefronts (maxit may have changed since the last call)
      call ensure_wavefront_container(wafc, conf%wt%maxit)

      ! Coordinate system and earth radius as seen by the ray equations
      coordsys = conf%velint
      if (conf%rearth > 0.0_dbl) rearth = conf%rearth

      conf%sid = sid

      write(*,*) 'source', sid

      ! Reset for this source (clean slate)
      write(*,*) 'wavefront tracking...'
      call reset_wavefronts_and_arrivals(wafc, recs, recmode, conf)
      call setup_strip_for_point_source(vmod, sous, recs, conf, head, tail)

      ! Initial situation time t=0 gets stored as first iteration
      conf%wt%curit = 1
      call store_strip(head, tail, wafc, conf)

      ! Start the computation (evolution of the bicharacteristic strip)
      do i=2, conf%wt%maxit
         conf%wt%curit = i

         ! Decide which ODE solver to use
         select case (conf%wt%mode)
          case(1)
            call update_strip(head, vmod, conf)
          case(2)
            call update_strip(head, vmod, conf)
            call update_spfa(head, tail)
         end select

         call remove_nodes(head, tail, conf)

         if (conf%wt%n_nod <= 3) then
            exit
         end if

         ! Interpolating new nodes, if necessary
         select case(conf%wt%interp)
          case(1)
            call insert_nodes_linear(head, tail, conf)
          case(2)
            call insert_nodes_splines(head, tail, conf)
         end select

         if (conf%wt%n_nod > max_strip_nodes) then
            call set_error(SWMP_ERROR_NUMERICAL, &
               "Wavefront grew beyond the maximum number of nodes; reduce max_iterations or dt")
            status = SWMP_ERROR_NUMERICAL
            return
         end if

         ! Store the current computation step
         call store_strip(head, tail, wafc, conf)

         select case (conf%wt%mode)
          case(2)
            call update_dinr(head, tail)
         end select
      end do

      ! Extract arrival information
      write(*,*) 'arrival information extraction...'
      call receiver_processing(recs, wafc, conf)

      ! Extract raypaths and compute frechet if needed
      if (conf%do_rays > 0) then
         call extract_ray_paths_for_point_source(recs, wafc, conf)
         call analyze_ray_paths_for_point_source(recs, conf)

         ! Compute frechet matrix
         if (conf%do_frechet == 1) then
            if (conf%enable_file_output == 1) then
               call save_frechet_matrix(recs, vmod, conf)
            else
               call compute_frechet_to_crs(recs, vmod, jac)
            end if
         end if
      end if

      ! Results now in module variables (recs, wafc, jac)
      ! Ready for retrieval via get_*_from_memory() functions

   end function forward_single_source

   !---------------------------------------------------------------------------!



! Setter and Getters to set (every)thing from Python

   ! dt - ode solver time step size
   subroutine get_dt(dt)bind(c,name="get_dt")
      real(kind=c_float),intent(out) :: dt
      dt=conf%wt%dt
   end subroutine get_dt

   subroutine set_dt(dt)bind(c,name="set_dt")
      real(kind=c_float),intent(in),value :: dt
      conf%wt%dt=dt
   end subroutine set_dt

   ! maxit - maximum number of iterations
   subroutine get_maxit(maxit)bind(c,name="get_maxit")
      integer(kind=c_int),intent(out) :: maxit
      maxit=conf%wt%maxit
   end subroutine get_maxit

   subroutine set_maxit(maxit)bind(c,name="set_maxit")
      integer(kind=c_int),intent(in),value :: maxit
      conf%wt%maxit=maxit
   end subroutine set_maxit

   ! nsenod/n_senod - initial numbe rof nodes on bicharactersitic strip
   subroutine get_nsenod(nsenod)bind(c,name="get_nsenod")
      integer(kind=c_int),intent(out) :: nsenod
      nsenod=conf%wt%n_senod
   end subroutine get_nsenod

   subroutine set_nsenod(nsenod)bind(c,name="set_nsenod")
      integer(kind=c_int),intent(in),value :: nsenod
      conf%wt%n_senod=nsenod
   end subroutine set_nsenod

   ! mode - kinematic (1) kinematic and spreading (2)
   subroutine get_mode(mode)bind(c,name="get_mode")
      integer(kind=c_int),intent(out) :: mode
      mode=conf%wt%mode
   end subroutine get_mode

   subroutine set_mode(mode)bind(c,name="set_mode")
      integer(kind=c_int),intent(in),value :: mode
      conf%wt%mode=mode
   end subroutine set_mode

   ! solver - 4th ordRK (1) 5th ord RK (2) 5th ord adaptive RK (3)
   subroutine get_solver(solver)bind(c,name="get_solver")
      integer(kind=c_int),intent(out) :: solver
      solver=conf%wt%solver
   end subroutine get_solver

   subroutine set_solver(solver)bind(c,name="set_solver")
      integer(kind=c_int),intent(in),value :: solver
      conf%wt%solver=solver
   end subroutine set_solver

   ! interp - interpolator (1) linear) (2) weighted average
   subroutine get_interp(interp)bind(c,name="get_interp")
      integer(kind=c_int),intent(out) :: interp
      interp=conf%wt%interp
   end subroutine get_interp

   subroutine set_interp(interp)bind(c,name="set_interp")
      integer(kind=c_int),intent(in),value :: interp
      conf%wt%interp=interp
   end subroutine set_interp

   ! mar - maximum number of arrivals for a receiver
   subroutine get_mar(mar)bind(c,name="get_mar")
      integer(kind=c_int),intent(out) :: mar
      mar=recs%mar
   end subroutine get_mar

   subroutine set_mar(mar)bind(c,name="set_mar")
      integer(kind=c_int),intent(in),value :: mar

      ! arrivals are stored per receiver, resize the storage if it exists already
      if (associated(recs%ariv)) then
         if (size(recs%ariv,2)/=mar) then
            call free_raypaths(recs)
            deallocate(recs%ariv)
            allocate(recs%ariv(recs%nn,mar))
            recs%nar=0
            if (associated(conf%tonar)) deallocate(conf%tonar)
            allocate(conf%tonar(mar))
            conf%tonar=0
         end if
      end if
      recs%mar=mar
   end subroutine set_mar

   ! velint - velocity interpolationi (1) Cartesian cubic b splines (2) Spherical splines
   subroutine get_velint(velint)bind(c,name="get_velint")
      integer(kind=c_int),intent(out) :: velint
      velint=conf%velint
   end subroutine get_velint

   subroutine set_velint(velint)bind(c,name="set_velint")
      integer(kind=c_int),intent(in),value :: velint
      conf%velint=velint
   end subroutine set_velint


   subroutine get_rearth(rearth)bind(c,name="get_rearth")
      real(kind=c_float),intent(out) :: rearth
      rearth=conf%rearth
   end subroutine get_rearth

   subroutine set_rearth(rearth)bind(c,name="set_rearth")
      real(kind=c_float),intent(in),value :: rearth
      conf%rearth=rearth
   end subroutine set_rearth


   subroutine get_recmode(recmode)bind(c,name="get_recmode")
      integer(kind=c_int),intent(out) :: recmode
      recmode=conf%recmode
   end subroutine get_recmode

   subroutine set_recmode(recmode)bind(c,name="set_recmode")
      integer(kind=c_int),intent(in),value :: recmode
      conf%recmode=recmode
   end subroutine set_recmode

   ! out_wafint - extract/store every n-th wavefront
   subroutine set_wavefront_interval(n) bind(c, name="set_wavefront_interval")
      integer(kind=c_int), intent(in), value :: n
      conf%out_wafint = max(1, n)
   end subroutine set_wavefront_interval

   subroutine set_do_rays(flag) bind(c, name="set_do_rays")
      integer(kind=c_int), intent(in), value :: flag
      conf%do_rays = flag
   end subroutine set_do_rays

   subroutine set_do_frechet(flag) bind(c, name="set_do_frechet")
      integer(kind=c_int), intent(in), value :: flag
      conf%do_frechet = flag
   end subroutine set_do_frechet


   subroutine get_model_meta_data(x0,y0,nx,ny,dx,dy,cn) bind(c,name='get_model_meta_data')
      real(kind=c_float),intent(out) :: x0,y0,dx,dy
      integer(kind=c_int),intent(out) :: nx,ny,cn

      x0=vmod%x0
      y0=vmod%y0
      nx=vmod%nx
      ny=vmod%ny
      dx=vmod%dx
      dy=vmod%dy
      cn=vmod%cn

   end subroutine get_model_meta_data

   subroutine get_model_vector(val,nx,ny,cn)bind(c,name='get_model_vector')

      integer(kind=c_int), intent (in) :: nx,ny,cn
      real(kind=c_float), intent(out) :: val((nx+cn*2)*(ny+cn*2))

      integer i,j,k

      do i=1,vmod%nx+vmod%cn*2
         do j=1,vmod%ny+vmod%cn*2
            call velnod2id(i,j,vmod,k)
            val(k)=vmod%val(i,j)
         end do
      end do

   end subroutine get_model_vector

   subroutine set_model_vector(val,nx,ny,cn)bind(c,name='set_model_vector')

      integer(kind=c_int), intent (in) :: nx,ny,cn
      real(c_float), intent(in) :: val((nx+cn*2)*(ny+cn*2))

      integer i,j,k

      do i=1,vmod%nx+vmod%cn*2
         do j=1,vmod%ny+vmod%cn*2
            call velnod2id(i,j,vmod,k)
            vmod%val(i,j)=val(k)
         end do
      end do

   end subroutine set_model_vector

   subroutine set_velocity_model_from_memory(x0, y0, nx, ny, dx, dy, cn, values) &
      bind(c, name="set_velocity_model_from_memory")
      ! Set complete velocity model from memory (file-free API)
      !
      ! This function initializes the velocity model structure with metadata
      ! and values, enabling file-free initialization
      !
      ! Args:
      !   x0, y0: Lower-left corner coordinates
      !   nx, ny: Grid dimensions
      !   dx, dy: Grid spacing
      !   cn: Number of cushion nodes
      !   values: Flattened velocity array in Fortran order

      use iso_c_binding
      use my_types
      implicit none

      real(c_float), value, intent(in) :: x0, y0, dx, dy
      integer(c_int), value, intent(in) :: nx, ny, cn
      real(c_float), dimension((nx+cn*2)*(ny+cn*2)), intent(in) :: values

      integer :: i, j, k

      ! Deallocate existing model if allocated
      if (associated(vmod%val)) then
         deallocate(vmod%val)
      end if

      ! Set model metadata
      vmod%x0 = x0
      vmod%y0 = y0
      vmod%nx = nx
      vmod%ny = ny
      vmod%dx = dx
      vmod%dy = dy
      vmod%cn = cn

      ! Allocate and populate velocity values
      allocate(vmod%val(nx + cn*2, ny + cn*2))
      do i = 1, vmod%nx + vmod%cn*2
         do j = 1, vmod%ny + vmod%cn*2
            call velnod2id(i, j, vmod, k)
            vmod%val(i, j) = values(k)
         end do
      end do

      ! Set domain bounds for conf
      conf%xmin = vmod%x0 - vmod%cn * vmod%dx
      conf%ymin = vmod%y0 - vmod%cn * vmod%dy
      conf%xmax = (vmod%nx + vmod%cn) * vmod%dx + vmod%x0
      conf%ymax = (vmod%ny + vmod%cn) * vmod%dy + vmod%y0

   end subroutine set_velocity_model_from_memory

   subroutine get_resampled_model_meta_data(x0,y0,nx,ny,dx,dy,cn) bind(c,name='get_resampled_model_meta_data')
      real(kind=c_float),intent(out) :: x0,y0,dx,dy
      integer(kind=c_int),intent(out) :: nx,ny,cn

      x0=resavmod%x0
      y0=resavmod%y0
      nx=resavmod%nx
      ny=resavmod%ny
      dx=resavmod%dx
      dy=resavmod%dy
      cn=resavmod%cn

   end subroutine get_resampled_model_meta_data

   subroutine get_resampled_model_vector(val,nx,ny,cn)bind(c,name='get_resampled_model_vector')

      integer(kind=c_int), intent (in) :: nx,ny,cn
      real(kind=c_float), intent(out) :: val((nx+cn*2)*(ny+cn*2))

      integer i,j,k

      do i=1,resavmod%nx+resavmod%cn*2
         do j=1,resavmod%ny+resavmod%cn*2
            call velnod2id(i,j,resavmod,k)
            val(k)=resavmod%val(i,j)
         end do
      end do

   end subroutine get_resampled_model_vector

   !---------------------------------------------------------------------------!
   ! Set sources from memory (file-free API)
   !---------------------------------------------------------------------------!
   subroutine set_sources_from_memory(n, source_type, positions) &
      bind(c, name="set_sources_from_memory")
      ! Set sources from memory arrays (no file I/O)
      !
      ! Args:
      !   n: Number of sources
      !   source_type: Source type (1=point source, 2=plane wave)
      !   positions: Array of source positions (n, 2) - [x/lon, y/lat]
      !
      ! Returns:
      !   0 on success, negative on error

      use iso_c_binding
      use my_types
      implicit none

      integer(c_int), value, intent(in) :: n
      integer(c_int), value, intent(in) :: source_type
      real(c_double), dimension(n,2), intent(in) :: positions

      integer :: i

      ! Deallocate existing source data if allocated
      if (associated(sous%pos)) then
         deallocate(sous%pos)
      end if
      if (associated(sous%agi)) then
         deallocate(sous%agi)
      end if

      ! Set source parameters
      sous%nn = n
      sous%type = source_type

      ! Allocate and populate source positions
      allocate(sous%pos(n, 2))
      do i = 1, n
         sous%pos(i, 1) = positions(i, 1)
         sous%pos(i, 2) = positions(i, 2)
      end do

      ! Allocate angle array (not currently used for point sources, but needed for structure)
      allocate(sous%agi(n))
      sous%agi = 0.0_dbl

   end subroutine set_sources_from_memory

   !---------------------------------------------------------------------------!
   ! Set receivers from memory (file-free API)
   !---------------------------------------------------------------------------!
   subroutine set_receivers_from_memory(n, max_arrivals, positions) &
      bind(c, name="set_receivers_from_memory")
      ! Set receivers from memory arrays (no file I/O)
      !
      ! Args:
      !   n: Number of receivers
      !   max_arrivals: Maximum number of arrivals per receiver
      !   positions: Array of receiver positions (n, 2) - [x/lon, y/lat]
      !
      ! Returns:
      !   0 on success, negative on error

      use iso_c_binding
      use my_types
      implicit none

      integer(c_int), value, intent(in) :: n
      integer(c_int), value, intent(in) :: max_arrivals
      real(c_double), dimension(n,2), intent(in) :: positions

      integer :: i

      ! Deallocate existing receiver data if allocated
      if (associated(recs%pos)) then
         deallocate(recs%pos)
      end if
      if (associated(recs%nar)) then
         deallocate(recs%nar)
      end if
      if (associated(recs%stat)) then
         deallocate(recs%stat)
      end if
      if (associated(recs%ariv)) then
         call free_raypaths(recs)
         deallocate(recs%ariv)
      end if

      ! Set receiver parameters
      recs%nn = n
      recs%mar = max_arrivals

      ! Allocate and populate receiver positions
      allocate(recs%pos(n, 2))
      do i = 1, n
         recs%pos(i, 1) = positions(i, 1)
         recs%pos(i, 2) = positions(i, 2)
      end do

      ! Allocate receiver arrays (matching read_rat_conf pattern)
      allocate(recs%nar(n))
      recs%nar = 0
      allocate(recs%stat(n))
      recs%stat = 0
      allocate(recs%ariv(n, max_arrivals))

      ! Setup tonar array if conf is initialized
      if (associated(conf%tonar)) then
         deallocate(conf%tonar)
      end if
      allocate(conf%tonar(max_arrivals))
      conf%tonar = 0

      ! Set recmode to 0 (all receivers active) for file-free API
      conf%recmode = 0

   end subroutine set_receivers_from_memory


   subroutine read_observations(fn_ptr,fn_ptr_length) bind(c,name='read_observations')
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str
      call c_f_pointer(fn_ptr, fn_str)
      call read_observed_arrivals(obs,fn_str)
   end subroutine read_observations



   subroutine read_predictions(fn_ptr,fn_ptr_length) bind(c,name='read_predictions')
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str
      call c_f_pointer(fn_ptr, fn_str)
      call read_predicted_arrivals(pred,fn_str)
   end subroutine read_predictions


   subroutine get_number_of_observations(n) bind(c,name='get_number_of_observations')
      integer(kind=c_int), intent(out) :: n
      n =obs%n
   end subroutine get_number_of_observations

   subroutine get_number_of_predictions(n) bind(c,name='get_number_of_predictions')
      integer(kind=c_int), intent(out) :: n
      n =pred%n
   end subroutine get_number_of_predictions



   subroutine get_obervations(val,n) bind(c,name='get_observations')
      integer(kind=c_int) :: n
      real(c_float)  :: val(obs%n,6)
      integer i

      do i=1,obs%n
         val(i,1) =obs%sou(i)
         val(i,2) =obs%rec(i)
         val(i,3) =obs%arn(i)
         val(i,4) =obs%art(i)
         val(i,5) =obs%azi(i)
         val(i,6) =obs%unc(i)
      end do


   end subroutine get_obervations



   subroutine get_predictions(val,n) bind(c,name='get_predictions')
      integer(kind=c_int) :: n
      real(c_float) :: val(pred%n,5)
      integer i

      do i=1,pred%n
         val(i,1) = pred%sou(i)
         val(i,2) = pred%rec(i)
         val(i,3) = pred%arn(i)
         val(i,4) = pred%art(i)
         val(i,5) = pred%azi(i)
      end do

   end subroutine get_predictions


   subroutine get_sparse_jacobian(jrow,jcol,jval,n)bind(c,name="get_sparse_jacobian")

      integer(kind=c_int), intent(in), value :: n
      real(kind=c_float), intent(out) :: jrow(n),jcol(n),jval(n)

      integer :: i,j

      j=0
      do i=1,size(jac%val,1)
         do while (j<jac%n1)               ! skips rows without entries
            if (jac%row(j+1)>i) exit
            j=j+1
         end do
         jrow(i)=j
         jcol(i)=jac%col(i)
         jval(i)=jac%val(i)
      end do

   end subroutine get_sparse_jacobian

   subroutine read_jacobian() bind(c,name="read_jacobian")

      ! local variables
      type(frechet_matrix_header):: freha

      integer :: nre
      integer:: i,j,k,icol,irow
      type(list_index):: rain


      ! read frechet matrix header infromation
      call read_frechet_header(freha,conf%ofn_frechet_hdr)

      ! laod the ray index
      rain%n=freha%n1
      allocate (rain%ind(rain%n,2))
      open(unit=input,file=conf%ofn_frechet_rai,status='old')
      do i=1,rain%n
         read(input,*) rain%ind(i,1),rain%ind(i,2)
      end do
      close(input)

      ! count the number of elements needed for the frechet matrix.
      ! We do not now before hand which rows have to be loaded
      ! This is due to multiarrival tomography

      open(unit=input,file=conf%ofn_frechet_rai,status='old')

      j=1
      nre=0
      jac%n1=0

      do i=1,rain%n
         nre=nre+(rain%ind(i,2)-rain%ind(i,1))+1
         jac%n1=jac%n1+1
         j=j+1
      end do
      close(input)


      allocate(jac%row(jac%n1+1))
      allocate(jac%val(nre))
      allocate(jac%col(nre))


      open(unit=bin,file=conf%ofn_frechet_mat,status='old',action='read',&
         access='direct',form='unformatted',recl=freha%recole)

      icol=1
      irow=0
      j=1

      do i=1,rain%n
         j=j+1
         irow=irow+1
         jac%row(irow)=icol
         do k=rain%ind(i,1),rain%ind(i,2)
            read(bin,rec=k) idum,jac%col(icol),jac%val(icol)
            icol=icol+1
         end do
      end do

      close(bin)
      close(input)

      jac%row(irow+1)=icol
      jac%n2=freha%n2
      call deallocate_list_index(rain)
   end subroutine read_jacobian

   subroutine get_sparse_jacobian_size(nr,nc,nnz) bind(c,name="get_sparse_jacobian_size")
      integer(kind=c_int),intent(out)::nr,nc,nnz
      if (.not. associated(jac%val)) then
         nr = 0
         nc = 0
         nnz = 0
         return
      end if
      nr=jac%n1
      nc=jac%n2
      nnz=size(jac%val,1)
   end subroutine get_sparse_jacobian_size


   !---------------------------------------------------------------------------!
   ! Control functions
   !---------------------------------------------------------------------------!

   function get_number_of_sources(n) result(status) bind(c, name="get_number_of_sources")
      ! Get total number of sources
      integer(c_int), intent(out) :: n
      integer(c_int) :: status
      n = sous%nn
      status = SWMP_SUCCESS
   end function get_number_of_sources

   function set_enable_file_output(enable) result(status) bind(c, name="set_enable_file_output")
      ! Enable/disable file output (0=no files, 1=write files)
      integer(c_int), intent(in), value :: enable
      integer(c_int) :: status
      conf%enable_file_output = enable
      status = SWMP_SUCCESS
   end function set_enable_file_output

   !---------------------------------------------------------------------------!
   ! Data extraction functions (retrieve results from module memory)
   !---------------------------------------------------------------------------!

   function get_number_of_arrivals_in_memory(n) result(status) bind(c, name="get_number_of_arrivals_in_memory")
      ! Count total arrivals from current recs state
      ! Handles variable arrivals per receiver
      integer(c_int), intent(out) :: n
      integer(c_int) :: status
      integer :: i, count

      status = SWMP_SUCCESS
      count = 0

      ! Sum actual arrivals across all receivers
      do i=1, recs%nn
         count = count + recs%nar(i)
      end do

      n = count
   end function get_number_of_arrivals_in_memory

   function get_arrivals_from_memory(receivers, arrival_nums, times, azis, spfs, n) &
      result(status) bind(c, name="get_arrivals_from_memory")
      ! Extract arrivals as flat arrays (predicted_arrivals format)
      ! Flattens 2D recs%ariv structure into 1D arrays
      integer(c_int), intent(in), value :: n
      integer(c_int), intent(out) :: receivers(n), arrival_nums(n)
      real(c_float), intent(out) :: times(n), azis(n), spfs(n)
      integer(c_int) :: status
      integer :: i, j, idx

      status = SWMP_SUCCESS
      idx = 0

      ! Flatten 2D structure into 1D arrays
      ! Handles variable arrival counts automatically
      do i=1, recs%nn
         do j=1, recs%nar(i)  ! Only iterate over ACTUAL arrivals
            idx = idx + 1
            receivers(idx) = i
            arrival_nums(idx) = j
            times(idx) = real(recs%ariv(i,j)%time, kind=c_float)
            azis(idx) = real(recs%ariv(i,j)%azi, kind=c_float)
            spfs(idx) = real(recs%ariv(i,j)%spf, kind=c_float)
         end do
      end do
   end function get_arrivals_from_memory

   function get_raypath_count_in_memory(n_paths, total_points) &
      result(status) bind(c, name="get_raypath_count_in_memory")
      ! Count raypaths and total points
      integer(c_int), intent(out) :: n_paths, total_points
      integer(c_int) :: status
      integer :: i, j, np, tp

      status = SWMP_SUCCESS
      np = 0
      tp = 0

      do i=1, recs%nn
         do j=1, recs%nar(i)
            if (recs%ariv(i,j)%path%n > 0) then
               np = np + 1
               tp = tp + recs%ariv(i,j)%path%n
            end if
         end do
      end do

      n_paths = np
      total_points = tp
   end function get_raypath_count_in_memory

   function get_raypath_metadata_from_memory(receivers, arrival_nums, npts, n) &
      result(status) bind(c, name="get_raypath_metadata_from_memory")
      ! Extract raypath metadata (which receiver, arrival, how many points)
      integer(c_int), intent(in), value :: n
      integer(c_int), intent(out) :: receivers(n), arrival_nums(n), npts(n)
      integer(c_int) :: status
      integer :: i, j, idx

      status = SWMP_SUCCESS
      idx = 0

      do i=1, recs%nn
         do j=1, recs%nar(i)
            if (recs%ariv(i,j)%path%n > 0) then
               idx = idx + 1
               receivers(idx) = i
               arrival_nums(idx) = j
               npts(idx) = recs%ariv(i,j)%path%n
            end if
         end do
      end do
   end function get_raypath_metadata_from_memory

   function get_raypath_positions_from_memory(positions, total_points) &
      result(status) bind(c, name="get_raypath_positions_from_memory")
      ! Extract raypath positions (flattened)
      integer(c_int), intent(in), value :: total_points
      real(c_float), intent(out) :: positions(total_points, 2)
      integer(c_int) :: status
      integer :: i, j, k, offset

      status = SWMP_SUCCESS
      offset = 0

      do i=1, recs%nn
         do j=1, recs%nar(i)
            if (recs%ariv(i,j)%path%n > 0) then
               do k=1, recs%ariv(i,j)%path%n
                  offset = offset + 1
                  positions(offset, 1) = real(recs%ariv(i,j)%path%pos(k, 1), kind=c_float)
                  positions(offset, 2) = real(recs%ariv(i,j)%path%pos(k, 2), kind=c_float)
               end do
            end if
         end do
      end do
   end function get_raypath_positions_from_memory

   !---------------------------------------------------------------------------!

   subroutine walk_wavefronts(n_segments, n_points, iterations, npts, positions)
      ! Visit the stored wavefronts segment by segment. Every out_wafint-th
      ! wavefront is visited, starting with iteration out_wafint. A wavefront is
      ! split where neighbouring nodes are not connected; a wavefront that is
      ! connected all the way round is returned as one closed segment.
      !
      ! Counts the segments and points, and fills the optional arrays if given.
      integer, intent(out) :: n_segments, n_points
      integer(c_int), intent(out), optional :: iterations(:), npts(:)
      real(c_float), intent(out), optional :: positions(:,:)
      integer :: i, k, m, n, row, start, len
      integer, allocatable :: order(:)
      logical, allocatable :: linked(:)

      n_segments = 0
      n_points = 0
      if (.not. associated(wafc%waf)) return

      do i = conf%out_wafint, min(conf%wt%maxit, wafc%n), conf%out_wafint
         n = wafc%waf(i)%n_nod
         if (n < 2) cycle

         ! storage rows in strip order, and whether each one connects to the next
         allocate(order(n), linked(n))
         k = wafc%waf(i)%headpid
         do m = 1, n
            call locate_in_list_index(wafc%waf(i)%index, k, row)
            order(m) = wafc%waf(i)%index%ind(row, 2)
            linked(m) = wafc%waf(i)%con(order(m), 2) == 1
            k = wafc%waf(i)%neig(order(m), 2)
         end do
         linked(n) = linked(n) .and. wafc%waf(i)%con(order(1), 1) == 1

         ! begin behind a gap so that no segment is cut at the head of the strip
         start = 1
         do m = 1, n
            if (.not. linked(m)) then
               start = mod(m, n) + 1
               exit
            end if
         end do

         len = 0
         do m = 0, n-1
            row = mod(start-1+m, n) + 1
            len = len + 1
            if (.not. linked(row)) then
               call add_segment(m-len+1, len)
               len = 0
            end if
         end do
         if (len > 0) call add_segment(0, n+1)   ! no gap at all: closed

         deallocate(order, linked)
      end do

   contains

      subroutine add_segment(first, length)
         integer, intent(in) :: first, length
         integer :: l
         if (length < 2) return
         n_segments = n_segments + 1
         if (present(npts)) then
            iterations(n_segments) = i
            npts(n_segments) = length
            do l = 1, length
               positions(n_points+l, 1:2) = real( &
                  wafc%waf(i)%pos(order(mod(start-1+first+l-1, n)+1), 1:2), kind=c_float)
            end do
         end if
         n_points = n_points + length
      end subroutine add_segment

   end subroutine walk_wavefronts

   function get_wavefront_count_in_memory(n_segments, total_points) &
      result(status) bind(c, name="get_wavefront_count_in_memory")
      ! Count wavefront segments and their points for the last source
      integer(c_int), intent(out) :: n_segments, total_points
      integer(c_int) :: status

      call walk_wavefronts(n_segments, total_points)
      status = SWMP_SUCCESS
   end function get_wavefront_count_in_memory

   function get_wavefronts_from_memory(iterations, npts, positions, n_segments, total_points) &
      result(status) bind(c, name="get_wavefronts_from_memory")
      ! Extract wavefront segments. The travel time is (iteration-1)*dt.
      integer(c_int), intent(in), value :: n_segments, total_points
      integer(c_int), intent(out) :: iterations(n_segments), npts(n_segments)
      real(c_float), intent(out) :: positions(total_points, 2)
      integer(c_int) :: status
      integer :: ns, np

      call walk_wavefronts(ns, np)
      if (ns /= n_segments .or. np /= total_points) then
         call set_error(SWMP_ERROR_INVALID_PARAM, "Wavefront array sizes do not match")
         status = SWMP_ERROR_INVALID_PARAM
         return
      end if
      call walk_wavefronts(ns, np, iterations, npts, positions)
      status = SWMP_SUCCESS
   end function get_wavefronts_from_memory

   !---------------------------------------------------------------------------!

   ! Filepath getters
   subroutine get_arrival_prediction_filepath(fn_ptr,fn_ptr_length)bind(c,name="get_arrival_prediction_filepath")
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str
      call c_f_pointer(fn_ptr, fn_str)
      fn_str=conf%ofn_arrivals
   end subroutine get_arrival_prediction_filepath

   subroutine get_rapyath_prediction_filepath(fn_ptr,fn_ptr_length)bind(c,name="get_raypath_prediction_filepath")
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str
      call c_f_pointer(fn_ptr, fn_str)
      fn_str=conf%ofn_raypaths
   end subroutine get_rapyath_prediction_filepath

   subroutine get_wavefront_prediction_filepath(fn_ptr,fn_ptr_length)bind(c,name="get_wavefront_prediction_filepath")
      type(c_ptr), value::  fn_ptr
      integer(c_int),value :: fn_ptr_length
      character(len=fn_ptr_length,kind=c_char), pointer :: fn_str
      call c_f_pointer(fn_ptr, fn_str)
      fn_str=conf%ofn_wavefronts
   end subroutine get_wavefront_prediction_filepath


end module rat







