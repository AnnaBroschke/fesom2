!> Collecting the state vector variables from model fields
!!
!! This subroutine is called during the forecast 
!! phase propagation of each ensemble member. 
!! The supplied state vector has to be initialized
!! from the model fields (typically via a module). 
!! With parallelization, MPI communication might be 
!! required to initialize state vectors for all 
!! subdomains on the model PEs. 
!!
!! The routine is executed by each process that is
!! participating in the model integrations.
!!
!! __Revision history:__
!! * 2004-11 - Lars Nerger - Initial code
!! * 2019-11 - Longjiang Mu - Initial commit for AWI-CM3
!! * 2022-03 - Frauke B     - Removed sea-ice, added velocities
!! * 2025-12 - Lars Nerger - Revision for PDAF3
!! * 2026-02 - Lars Nerger  - Adaption for FESOM2.6
!! * 2016    - Anna Broschke- Adaption for fexible state vector and spectrals
!!
subroutine collect_state_pdaf(dim_p, state_p)

  use PDAF, &
       only: PDAF_get_assim_flag
  use parallel_pdaf_mod, &
       only: mype_world
  use statevector_pdaf, &
       only: id, sfields, nfields
  use fesom_pdaf, &
       only: nlmax, daynew, timenew, mydim_nod2d, &
       eta_n, uv, wvel, tracers, uvnode,& ! MLD1, MLD2,sigma0, &
       GloPCO2surf, GloCO2flux, PAR3D, & ! export, Diags3D, 
       a_ice  ! PistonVelocity, alphaCO2, 
#if defined(__RECOM_WAVEBANDS)
  use fesom_pdaf, &
      only: Edz3D, Esz3D, Euz3D, Eutop3D, tlam
#endif


  implicit none
  
! *** Arguments ***
  integer, intent(in) :: dim_p            !< PE-local state dimension
  real, intent(inout) :: state_p(dim_p)   !< Local state vector

! *** Local variables
  integer :: i, k, b, s, istate, ifesom, cnt   !< Counters
  
! Debugging:
  logical            :: debugmode
  integer            :: fileID_debug
  character(len=5)   :: mype_string, tim_string
  character(len=3)   :: day_string
  integer            :: assim_flag

  ! Set debug output
  debugmode = .true.


! *************************************************
! *** Initialize state vector from model fields ***
! *************************************************

   ! *** Dimensions of FESOM arrays:
   ! * eta_n          (myDim_nod2D + eDim_nod2D)            ! Sea Surface Height
   ! * UV(1,:,:)      (1, nl-1, myDim_elem2D + eDim_elem2D) ! Velocity u
   ! * UV(2,:,:)      (1, nl-1, myDim_elem2D + eDim_elem2D) ! Velocity v
   ! * wvel           (nl,   myDim_nod2D + eDim_nod2D)      ! Velocity w
   ! * tracers%data(1)%values(:,:)  (nl-1, myDim_nod2D + eDim_nod2D, 1)   ! Temperature
   ! * tracers%data(2)%values(:,:)  (nl-1, myDim_nod2D + eDim_nod2D, 1)   ! Salinity
   ! * uvnode(1,:,:)   (1, nl-1, myDim_elem2D + eDim_elem2D) ! Velocity u interpolated on nodes
   ! * uvnode(2,:,:)   (1, nl-1, myDim_elem2D + eDim_elem2D) ! Velocity v interpolated on nodes
   ! * a_ice          (myDim_nod2D + eDim_nod2D)            ! Sea-ice concentration
   ! ***
!Spectral varibles
        ! *** Dimensions of spectal varibles ***
        ! Edz3D (nl -1 , nodesize, tlam)        ! direct
        ! Esz3D (nl -1 , nodesize, tlam)        !difuse
        ! Euz3D (nl -1 , nodesize, tlam)        !upwelling
        ! Eutop3D (nl -1 , nodesize, tlam)      !upwelling top of layer
        !**************************************



  ! SSH
  if (id%SSH > 0) then
        do i = 1, myDim_nod2D
               state_p(i + sfields(id%SSH)%off) = eta_n(i)
        end do
  end if

  ! u and v velocities (interpolated on nodes)
   
  ! U
  if (id%u > 0) then
         s = sfields(id%u)%off
         do i = 1, myDim_nod2D
            do k =1, nlmax
                s = s + 1
                state_p(s) = UVnode(1, k, i)
            end do
         end do
  end if

  ! V
  if (id%v > 0) then
        s = sfields(id%v)%off
        do i = 1, myDim_nod2D
           do k =1, nlmax
              s = s + 1
              state_p(s) = UVnode(2, k, i)
           end do
        end do
  end if

  ! w velocity
  if (id%w > 0 ) then
        s = sfields(id%w)%off
        do i = 1, myDim_nod2D
           do k = 1, nlmax
              s = s + 1
              state_p(s) = wvel(k, i)
           end do
        end do
  end if 
   
  ! temp and salt are model 3D tracers.
   
  ! sea-ice concentration
  if (id%a_ice >0 ) then
        s = sfields(id%a_ice)%off
        do i = 1, myDim_nod2D
                s = s + 1
                state_p(s) = a_ice(i)
        end do
  end if

  ! potential density
  if (id%sigma > 0) then
        s = sfields(id%sigma)%off
        do i = 1, myDim_nod2D
              do k = 1, nlmax
                 s = s + 1
                 !state_p(s) = 1e-3 * sigma0(k, i)
              enddo
         enddo
  end if

  ! model 3D tracers
  do istate = 1, nfields
     if (sfields(istate)%trnumfesom>0) then

        ifesom = sfields(istate)%trnumfesom  ! index of field in model tracer array

        s = 0
        do i = 1, myDim_nod2D
           do k = 1, nlmax
              s = s + 1
              state_p(s + sfields(istate)%off) = tracers%data(ifesom)%values(k, i)
           enddo
        enddo
     end if
  enddo

  ! biogeochem 2D fields
  if (id%pCO2s > 0) then
        do i = 1, myDim_nod2D
           state_p(i + sfields(id% pCO2s)%off)    = GloPCO2surf(i)    ! surface ocean partial pressure CO2
        enddo
  end if

  if (id%CO2f >0 ) then
        do i = 1, myDim_nod2D
           state_p(i + sfields(id% CO2f)%off)     = GloCO2flux(i)     ! CO2 flux (from atmosphere into ocean)
        enddo
  end if

  if (id%export > 0 ) then
           do i = 1, myDim_nod2D
              !state_p(i + sfields(id% export)%off)    = export(i)         ! Export through particle sinking
           enddo
  end if

  if (id%alphaCO2 > 0 ) then
           do i = 1, myDim_nod2D
              !state_p(i + sfields(id% alphaCO2)%off)  = alphaCO2(i)       ! Solubility of CO2
           enddo
  end if

  if (id%PistonVel > 0) then
           do i = 1, myDim_nod2D
              !state_p(i + sfields(id% PistonVel)%off) = PistonVelocity(i) ! Air-sea gas transfer velocity
           enddo
  end if


! Direct light
#ifdef __RECOM_WAVEBANDS
do cnt =1, tlam
        if (id%Edz3D(cnt) > 0) then
                s = sfields(id%Edz3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                state_p(s) = Edz3D(k,i,cnt)
                        end do
                end do
         end if
        ! if (mype_world ==0)  WRITE(*,*) "debug collect", Edz3D(1:3,1:3,cnt)
!Diffuse
        if (id%Esz3D(cnt) > 0) then
                s = sfields(id%Esz3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                state_p(s) = Esz3D(k,i,cnt)
                        end do
                end do
         end if
         if (mype_world==0) then
   write(*,'(a,G15.6,a,G15.6)') 'COLLECT-CHECK Esz3D max=', maxval(abs(Esz3D)), &
        ' Euz3D max=', maxval(abs(Euz3D))
end if
 
!upwelling
        if (id%Euz3D(cnt) > 0) then
                s = sfields(id%Euz3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                state_p(s) = Euz3D(k,i,cnt)
                        end do
                end do
         end if
!upwelling top of layer
        if (id%Eutop3D(cnt) > 0) then
                s = sfields(id%Eutop3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                state_p(s) = Eutop3D(k,i,cnt)
                        end do
                end do
         end if
end do
#endif
 
! diagnostic biogeochemical 3D fields
 if (id%PAR >0 ) then
         s = 0
         do i = 1, myDim_nod2D
            do k = 1, nlmax        
               s = s + 1
               state_p(s + sfields(id% PAR)%off)    = PAR3D(k, i)      ! photosynthetically active radiation
            enddo
         enddo
 end if

 if (id%NPPn > 0) then
        s = 0
        do i = 1, myDim_nod2D
              do k = 1, nlmax        
                 s = s + 1
                 !state_p(s + sfields(id% NPPn)%off)   = diags3D(k, i, 1) ! net primary production small phytoplankton
              enddo
        enddo
 end if

 if ( id%NPPd > 0) then
        s = 0
        do i = 1, myDim_nod2D
              do k = 1, nlmax        
                 s = s + 1
                 !state_p(s + sfields(id% NPPd)%off)   = diags3D(k, i, 2) ! net primary production diatoms
              enddo
        enddo
end if


! ********************
! *** Debug output ***
! ********************

  ! Check whether analysis step was done
  call PDAF_get_assim_flag(assim_flag)

  writedebug:  if (debugmode .and. assim_flag>0 .and. mype_world==0) then

     ! print state vector
     write(day_string, '(i3.3)') daynew
     write(tim_string, '(i5.5)') int(timenew)
     fileID_debug=10
     open(unit=fileID_debug, file='collect_state_pdaf_'//day_string//'_'//tim_string//'.txt', status='unknown')

     ! SSH
     if (id%SSH > 0) then
        do i = 1, myDim_nod2D
                write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%SSH)%variable, i+sfields(id%SSH)%off, eta_n(i)
        end do
     end if

     ! U
     if (id%u > 0) then
        s = sfields(id%u)%off
        do i = 1, myDim_nod2D
                do k =1, nlmax
                        s = s + 1
                        write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%u)%variable, s, UVnode(1, k, i)
                end do
        end do
     end if
   
     ! V
     if (id%v >0 ) then
        s = sfields(id%v)%off
        do i = 1, myDim_nod2D
                do k =1, nlmax
                        s = s + 1
                        write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%v)%variable, s, UVnode(2, k, i)
                end do
        end do
     end if

     ! w velocity
     if (id%w > 0) then
        s = sfields(id%w)%off
        do i = 1, myDim_nod2D
                do k = 1, nlmax
                        s = s + 1
                        write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%w)%variable, s, wvel(k, i)
                end do
        end do
     end if


     ! temp and salt are model 3D tracers.
   
     ! sea-ice concentration
     if (id%a_ice > 0) then
        s = sfields(id%a_ice)%off
        do i = 1, myDim_nod2D
                s = s + 1
                write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%a_ice)%variable, s, a_ice(i)
        end do
     end if
#ifdef __RECOM_WAVEBANDS
     ! spectral
     do cnt =1, tlam
        if (id%Edz3D(cnt) > 0) then
                s = sfields(id%Edz3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%Edz3D(cnt))%variable, s, Edz3D(k, i,cnt)
                        end do
                end do
         end if

         if (id%Esz3D(cnt) > 0) then
                s = sfields(id%Esz3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%Esz3D(cnt))%variable, s, Esz3D(k, i,cnt)
                        end do
                end do
         end if

         if (id%Euz3D(cnt) > 0) then
                s = sfields(id%Euz3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%Euz3D(cnt))%variable, s, Euz3D(k, i,cnt)
                        end do
                end do
         end if

        if (id%Eutop3D(cnt) > 0) then
                s = sfields(id%Eutop3D(cnt))%off
                do i = 1, myDim_nod2D
                        do k = 1, nlmax
                                s = s+1
                                write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%Eutop3D(cnt))%variable, s, Eutop3D(k, i,cnt)
                        end do
                end do
         end if
      end do
#endif

     ! biogeochem 2D fields
     do i = 1, myDim_nod2D 
        if (id%pCO2s > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%pCO2s    )%variable, i + sfields(id% pCO2s)%off   , GloPCO2surf(i)    
       if (id%CO2f > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%CO2f     )%variable, i + sfields(id% CO2f)%off    , GloCO2flux(i)     
       !if (id%export > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%export   )%variable, i + sfields(id% export)%off   , export(i)         
       !if (id%alphaCO2 > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%alphaCO2 )%variable, i + sfields(id% alphaCO2)%off , alphaCO2(i)       
       !if (id%PistonVel > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%PistonVel)%variable, i + sfields(id% PistonVel)%off, PistonVelocity(i) 
     enddo

     ! diagnostic biogeochemical 3D fields
     s = 0
     do i = 1, myDim_nod2D
        do k = 1, nlmax
           s = s + 1
          if (id%PAR > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%PAR  )%variable, s + sfields(id% PAR)%off , PAR3D(k, i)     
          !if (id%NPPn > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%NPPn )%variable, s + sfields(id% NPPn)%off, diags3D(k, i, 1)
          !if (id%NPPd > 0) write(fileID_debug, '(a10,1x,i8,1x,G15.6)') sfields(id%NPPd )%variable, s + sfields(id% NPPd)%off, diags3D(k, i, 2)
        enddo
     enddo

      !Close debug-file
     close(fileID_debug)

  end if writedebug
  
end subroutine collect_state_pdaf
