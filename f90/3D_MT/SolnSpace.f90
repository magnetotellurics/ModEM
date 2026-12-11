module SolnSpace
!   higher level module to define EM solution and RHS objects
!   plus basic methods, linear algebra, dot products
!   3D MT version
!
! Defines: solnVector, sparseVector, rhsVector
! Uses: EMfield

use math_constants
use utilities
use sg_vector
use sg_boundary
use sg_sparse_vector
use transmitters
use ModelSpace

#ifdef HDF5
use ModEM_HDF5
use hdf5
#endif

implicit none

interface assignment (=)
   MODULE PROCEDURE copy_rhsVector
   MODULE PROCEDURE copy_solnVrhsV
   MODULE PROCEDURE copy_solnVector
   MODULE PROCEDURE copy_solnVectorMTX
   MODULE PROCEDURE copy_sparseVector
end interface

interface create
   MODULE PROCEDURE create_rhsVector
   MODULE PROCEDURE create_rhsVectorMTX
   MODULE PROCEDURE create_solnVector
   MODULE PROCEDURE create_solnVectorMTX
   MODULE PROCEDURE create_sparseVector
end interface

interface deall
   MODULE PROCEDURE deall_rhsVector
   MODULE PROCEDURE deall_rhsVectorMTX
   MODULE PROCEDURE deall_solnVector
   MODULE PROCEDURE deall_solnVectorMTX
   MODULE PROCEDURE deall_sparseVector
end interface

interface dotProd
   MODULE PROCEDURE dotProd_solnVector
   MODULE PROCEDURE dotProd_rhsVsolnV
   MODULE PROCEDURE dotProd_sparseVsolnV
end interface

  type :: solnVector_t
    !!   Generic solution type, same name must be used to allow
    !!   use of higher level inversion modules on different problems.
    !!
    !!   However, the specific implementation in this module
    !!    will depend on the specific problem.  This version is for 3D MT,
    !!  and collects solutions for both "polarizations" in a single
    !!   structure.  Thus the impedance operator acts on an object of this type.

    !! e is array of electric field solution vectors for nPol source
    !! polarizations; 2 for 3D MT - one electrical field solution for each
    !! allows a variable number of polarizations to accommodate other uses
    !! e.g. active source applications
	!! NM: to make it possibile to have both MT and CSEM in one eAll solution, the nPol must be general.
	!! Since nPol is defined from the Tx dictionary, there is NO need to have an abstract nPol.
	!! AK: added Pol_name for more flexible read/write. 2018-04-27
    integer		          :: nPol  
    integer ,pointer      :: Pol_index(:) 	
    character(20), pointer  :: Pol_name(:)
    type(cvector), pointer  :: pol(:)

    !! tx points to information in the transmitter dictionary about the source
    !!   used to compute the solution, e.g. omega/period;
    !!   do not duplicate it here to avoid potential problems
    integer 			:: tx = 0

    !! grid is a pointer to numerical discretization stored in SensMatrix
    type(grid_t), pointer	:: grid

    !! allocated when the solnVector was created but not yet deallocated
    logical			:: allocated = .false.

    !! avoid memory leaks: set this to true for function outputs only
    logical			:: temporary = .false.

    logical :: place_holder = .false.

  end type solnVector_t

  type :: solnVectorMTX_t
    !! Generic solution type for storing solutions from multiple transmitters
    integer						:: nTx = 0
    type(solnVector_t), pointer		:: solns(:)
    logical						:: allocated = .false.
    logical						:: temporary = .false.
  end type solnVectorMTX_t

  type :: sparseVector_t
    !!   Generic solution type, same name must be used to allow
    !!   use of higher level inversion modules on different problems.
    !!   Here we need nPol sparse vectors, one for each polarization
    !!    to represent linear data functionals on objects of type solnVector
    !!  this doesn't really need the grid... not used anywhere at the moment
    !!  but then the generic create interface shouldn't use it either
    !!  unless sparse vectors require the grid pointer for something.
    !! Since nPol is defined from the Tx dictionary, there is NO need to have an abstract nPol.
    integer						:: nPol  
    integer						:: nCoeff = 0
    type(sparsevecc), pointer	:: L(:)
    logical						:: allocated = .false.
    logical						:: temporary = .false.
    type(grid_t), pointer       :: grid
    integer						:: tx = 0
  end type sparseVector_t

  type :: RHS_t
     ! merges internal sources and boundary conditions into a single
     ! data structure; this is a compact representation of the right
     !  hand side for the induction equations for ONE mode
     ! this logic is not obvious, BUT: this can contain both source
     ! and BC; however, the source either has a sparse or full
     ! representation, can't have both. So, if nonzero_Source,
     ! check sparse_Source, otherwise, source is zero.

     character*3		:: adj = ''
     logical                    :: nonzero_BC     = .false.
     logical                    :: nonzero_Source = .false.
     logical                    :: sparse_Source  = .false.
     logical			:: allocated      = .false.
    logical					:: temporary = .false.
     type (cvector) 		:: s
     type (sparsevecc) 		:: sSparse
     type (cboundary) 		:: bc
     type(grid_t), pointer	:: grid
     integer                :: tx = 0
  end type RHS_t

  type :: rhsVector_t
     ! rhs data structure for multiple polarizations, the abstract
     !  full rhs used for the abstract full solnVector
     ! pointer to the grid needed for cleaner routines in this module.
     ! this logic is not obvious, BUT: this can contain both source
     ! and BC; however, the source either has a sparse or full
     ! representation, can't have both. So, if nonzero_Source,
     ! check sparse_Source, otherwise, source is zero.

     integer				:: nPol
     character(20), pointer	:: Pol_name(:) ! Ex or Ey
     type (RHS_t), pointer	:: b(:)
     logical                    :: nonzero_BC     = .false.
     logical                    :: nonzero_Source = .false.
     logical                    :: sparse_Source  = .false.
     logical				:: allocated = .false.
     logical				:: temporary = .false.
     type(grid_t), pointer	:: grid
     integer				:: tx = 0
  end type rhsVector_t

  type :: rhsVectorMTX_t
    !! Generic solution type for storing RHS's for multiple transmitters
    integer         :: nTx = 0
    type(rhsVector_t), pointer     :: combs(:)
    logical         :: allocated = .false.
  end type rhsVectorMTX_t

#ifdef HDF5
  type :: soln_group_iter_type
      type (solnVectorMTX_t), pointer :: vector_mtx => null()
      type (solnVector_t), pointer :: vector => null()
      integer :: pol_index = 0
  end type
#endif
contains

!**********************************************************************
!           Basic solnVector methods
!**********************************************************************

     subroutine create_solnVector(grid, iTx, e, place_holder)

     !  generic routine for creating the solnVector type for 3D problems:
     !  number of polarization obtained from the transmitter dictionary

       implicit none
       type(grid_t), intent(in), target	    :: grid
       integer, intent(in)                  :: iTx
       type (solnVector_t), intent(inout)		:: e
       logical, intent(in), optional :: place_holder

       ! local variables
       integer				:: k,istat,iPol
       logical :: place_holder_lcl

       if (present(place_holder)) then
            place_holder_lcl = place_holder
       else
            place_holder_lcl = .false.
       end if

       if (e%allocated) then
          if (associated(e%grid, target=grid) .and. (e%tx == iTx)) then
             ! do nothing
             return
          else
             call deall_solnVector(e)
          end if
       end if

       e%nPol = txDict(iTx)%nPol
	   allocate(e%Pol_index(e%nPol), STAT=istat)
       allocate(e%Pol_name(e%nPol), STAT=istat)

       do iPol=1,e%nPol
        e%Pol_index(iPol)=iPol
       end do

       ! set up the mode names based on transmitter type;
       ! for now, only set up for MT. Used for I/O.
       ! FIX (2026-07-27): boundary_ws.f90/boundary_wsS.f90's BC_x0_WS computes
       ! imode=1 as Ey-polarization (only E0%y set) and imode=2 as
       ! Ex-polarization (only E0%x set) -- the labels below previously had
       ! this backwards (Pol_name(1)='Ex'), mislabeling the ModeName string
       ! written into .esoln/.rhs file headers. Confirmed cosmetic-only: Pol_name
       ! is never read by DataFunc.f90 or any other data/impedance/Jacobian
       ! code (those use the plain integer index throughout), so this does not
       ! change Zxy/Zyx, transfer functions, -F predicted-data output, or
       ! inversion results -- only the descriptive label in solution/RHS files.
       if (trim(txDict(iTx)%tx_type) .eq. 'MT') then
        if (e%nPol == 2) then
            e%Pol_name(1) = 'Ey'
            e%Pol_name(2) = 'Ex'
        else
         call errStop('problem creating MT modes in create_solnVector')
        end if
       end if

       allocate(e%pol(e%nPol), STAT=istat)

       do k = 1,e%nPol
          call create_cvector(grid,e%pol(k),EDGE, place_holder=place_holder_lcl)
       enddo

       e % place_holder = place_holder_lcl
       e%tx = iTx
       e%grid => grid

	   e%allocated = .true.

     end subroutine create_solnVector

     !************************************************************
     subroutine deall_solnVector(e)

       !  3D  version
       implicit none
       type (solnVector_t), intent(inout)   :: e

       ! local variables
       integer				:: k, istat

       if (associated(e%pol)) then
          deallocate(e%Pol_index, STAT=istat)
          deallocate(e%Pol_name, STAT=istat)
          do k = 1,e%nPol
             call deall_cvector(e%pol(k))
          enddo
          deallocate(e%pol, STAT=istat)
       endif

       if(associated(e%grid)) then
           nullify(e%grid)
       endif

       e%allocated = .false.

     end subroutine deall_solnVector

     !************************************************************
     subroutine copy_solnVector(eOut,eIn)

       !  3D  version
       implicit none
       type (solnVector_t), intent(in)	:: eIn
       type (solnVector_t), intent(inout)	:: eOut

       ! local variables
       integer				:: k

       if (.not. eIn%allocated) then
         call errStop('input EM soln not allocated yet in copy_solnVector')
       endif

       call create_solnVector(eIn%grid,eIn%tx,eOut)

       do k = 1,eIn%nPol
          call copy_cvector(eOut%pol(k),eIn%pol(k))
       enddo

       eOut%allocated = eIn%allocated

       !if (eIn%temporary) then
       !   call deall_solnVector(eIn)
       !endif

     end subroutine copy_solnVector

     !**********************************************************************
     subroutine zero_solnVector(e)
     !  zeros a solution space object

       type(solnVector_t), intent(inout)	:: e

       ! local variables
       integer				:: k

       do k = 1,e%nPol
          call zero_cvector(e%pol(k))
       enddo

     end subroutine zero_solnVector

      ! **********************************************************************
      ! * Creates a random perturbation in the EM soln - used for testing
      subroutine random_solnVector(e,eps)

        implicit none
        type (solnVector_t), intent(inout)               :: e
        real (kind=prec), intent(in), optional           :: eps
        ! local
        integer     :: j,k

        if (.not. e%allocated) then
          call errStop('EM solution not allocated in random_solnVector')
        elseif (present(eps)) then
          do k = 1,e%nPol
            call random_cvector(e%pol(k),eps)
          end do
        else
          do k = 1,e%nPol
            call random_cvector(e%pol(k),0.05*ONE)
          end do
        end if

      end subroutine random_solnVector

     !**********************************************************************
     function dotProd_solnVector(FV1,FV2,Conj_Case) result(c)
       ! computes a dot product between solution vectors

       type (solnVector_t), intent(in)         :: FV1, FV2  ! full vectors
       logical, intent(in)                     :: conj_Case ! = .true.
       complex(kind=prec)       :: c

       !  local variables
       complex(kind=prec)   :: temp
       integer              :: k

       if((.not. FV1%allocated) .or. (.not. FV2%allocated)) then
            call errStop('solution vectors have to be allocated in dotProd_solnVector')
       elseif(FV1%tx .ne. FV2%tx) then
            call errStop('different transmitters on input to dotProd_solnVector')
       endif

       c = C_ZERO

       do k = 1,FV1%nPol
           if(Conj_Case) then
           temp = dotProd_cvector_f(FV1%pol(k),FV2%pol(k))
           else
           temp = dotProd_noConj_cvector_f(FV1%pol(k),FV2%pol(k))
          endif
          c = c + temp
       enddo

     end function dotProd_solnVector

     !**********************************************************************
     subroutine write_solnVector(e, prefix, pol_index, ftype)

         implicit none

         type (solnVector_t), intent(in) :: e
         character(len=*), intent(in) :: prefix
         integer, optional, intent(in) :: pol_index
         character(len=*), optional, intent(in) :: ftype

         character(len=512) :: fname, ftype_lcl, form
         character(len=512) :: iomsg
         integer :: iostat
         integer :: fid
         integer :: pol_index_lcl

         if (.not. e % allocated) then
             write(0,*) "ERROR: solnVector_t (argument e) must be allocated before calling write_solnVector"
             write(0,*) "ERROR: Allocate it by calling `create_solnVector` first"
             call ModEM_abort()
         end if

         if (present(pol_index)) then
             pol_index_lcl = pol_index
         else
             pol_index_lcl = 1
         end if

         if (present(ftype)) then
            ftype_lcl = ftype
         else
            ftype_lcl = 'binary'
         end if

         if (ftype_lcl == 'binary') then
            form = 'unformatted'
         else if (ftype_lcl == 'ascii') then
            form = 'formatted'
         else if (ftype_lcl == 'HDF5') then
            call compiled_with_HDF5_check()
            form = 'HDF5'
         else
             write(0,*) "Warning: Unkown ftype '", trim(ftype_lcl), "' passed into write_solnVector. "
             write(0,*) "Warning: Choices are: '[binary | ascii | HDF5 ]'"
             write(0,*) "Warning: reverting back to binary for esoln files"
             ftype_lcl = 'binary'
             form = 'unformatted'
         end if

         if (form == 'HDF5') then
             fname = construct_esoln_fname(prefix, e % tx, trim(e % pol_name(e % pol_index(pol_index_lcl))), '.h5')
         else
             fname = construct_esoln_fname(prefix, e % tx, trim(e % pol_name(e % pol_index(pol_index_lcl))), '.cvec')
             open(newunit=fid, file=trim(fname), action='write', form=form, status='replace', &
                    iostat=iostat, iomsg=iomsg)
             if (iostat /= 0) then
                 write(0,'(A, A, A)') "ERROR: There was an issue when opening: '", trim(fname), "' for writing:"
                 write(0,'(A, A)') "ERROR: Reason: ", trim(iomsg)
                 call ModEM_abort()
             end if
         end if

         write(6, '(A, i4.4, A, A, A, A)') "Saving electric solution for Tx: ", e % tx, " pol: '", &
             trim(e % pol_name(pol_index_lcl)), "' to file: ", trim(fname) 

         if (form == 'HDF5') then
             call compiled_with_HDF5_check()
#ifdef HDF5 
             call write_solnVector_HDF5(fname, e, pol_index)
#endif
         else
            call write_cvector(fid, e % pol(pol_index_lcl), ftype_lcl)
            close(fid)
         end if

     end subroutine write_solnVector

     !**********************************************************************
     subroutine read_solnVector(e, prefix, pol_index, ftype)

         implicit none

         type (solnVector_t), intent(inout) :: e
         character(len=*), intent(in) :: prefix
         integer, optional, intent(in) :: pol_index
         character(len=*), optional, intent(in) :: ftype

         character(len=512) :: fname, ftype_lcl, form
         character(len=512) :: iomsg
         integer :: fid
         integer :: pol_index_lcl
         integer :: iostat
         logical :: file_exists
#ifdef HDF5
         integer (kind=HID_T) :: file_id
#endif

         if (.not. e % allocated) then
             write(0,*) "ERROR: solnVector_t (argument e) msut be allocated before calling read_solnVector"
             write(0,*) "ERROR: Allocate it by calling `create_solnVector` first"
             call ModEM_abort()
         end if

         if (present(pol_index)) then
             pol_index_lcl = pol_index
         else
             pol_index_lcl = 1
         end if

         if (present(ftype)) then
            ftype_lcl = ftype
         else
            ftype_lcl = 'binary'
         end if

         if (ftype_lcl == 'binary') then
            form = 'unformatted'
         else if (ftype_lcl == 'ascii') then
            form = 'formatted'
         else if (ftype_lcl == 'HDF5') then
             call compiled_with_HDF5_check()
             form = 'HDF5'
         else
             write(0,*) "Warning: Unkown ftype '", trim(ftype_lcl), "' passed into read_solnVector. "
             write(0,*) "Warning: Choices are: '[binary | ascii | HDF5 ]'"
             write(0,*) "Warning: reverting back to binary for esoln files"
             ftype_lcl = 'binary'
             form = 'unformatted'
         end if

         if (form == 'binary' .or. form == 'ascii') then
             fname = construct_esoln_fname(prefix, e % tx, trim(e % pol_name(pol_index_lcl)), '.cvec')
         else if (form == 'HDF5') then
             fname = construct_esoln_fname(prefix, e % tx, trim(e % pol_name(pol_index_lcl)), '.h5')
         end if

         if (.not. does_esoln_file_exist(e, prefix, ftype=ftype_lcl)) then
             write(0,*) "ERROR: The file for this solnVector_t (argument e) does not exist"
             write(0,*) "ERROR: Could not find: ", trim(fname)
             call ModEM_abort()
         end if

         if (form == 'binary' .or. form == 'ascii') then
             open(newunit=fid, file=trim(fname), action='read', form=form, status='old', &
                    iostat=iostat, iomsg=iomsg)
             if (iostat /= 0) then
                 write(0,'(A, A, A)') "ERROR: There was an issue when opening: '", trim(fname), "' for reading:"
                 write(0,'(A, A)') "ERROR: Reason: ", trim(iomsg)
                 call ModEM_abort()
             end if

             call read_cvector(fid, e % pol(pol_index_lcl), ftype_lcl)
             close(fid)
        else if (form == 'HDF5') then
            call compiled_with_HDF5_check()
#ifdef HDF5
            call ModEM_HDF5_open_file(fname, H5F_ACC_RDONLY_F, file_id)
            call read_solnVector_groups(file_id, e=e, pol_index=pol_index_lcl)
            call ModEM_HDF5_close_file(file_id)
#endif
        end if

     end subroutine read_solnVector

#ifdef HDF5

     subroutine write_solnVector_HDF5(fname, e, pol_index)

         implicit none

         character (len=*), intent(in) :: fname
         type (solnVector_t), intent(in) :: e
         integer, optional, intent(in) :: pol_index

         integer (kind=HID_T) :: file_id
         integer :: pol_index_lcl

         if (present(pol_index)) then
             pol_index_lcl = pol_index
         else
             pol_index_lcl = 1
         end if

         call ModEM_HDF5_create_file(trim(fname), H5F_ACC_TRUNC_F, file_id)
         call write_solnVector_attributes(file_id)
         call write_solnVector_dimensions_hdf5(file_id, e, pol_index_lcl)
         call write_solnVector_vars_hdf5(file_id, e, pol_index_lcl)
         call ModEM_HDF5_close_file(file_id)

     end subroutine write_solnVector_HDF5

     subroutine write_solnVector_attributes(file_id)

         implicit none

         integer (kind=HID_T), intent(in) :: file_id

         character (len=512) :: hdf5_version_str

         call ModEM_HDF5_get_version(hdf5_version_str)
         call ModEM_HDF5_add_attr(file_id, '_HDF5_version', trim(hdf5_version_str))
         call ModEM_HDF5_add_attr(file_id, '_nc3_strict', 1)

     end subroutine write_solnVector_attributes

     subroutine write_solnVector_dimensions_hdf5(file_id, e, pol_index)

         implicit none

         integer (kind=HID_T), intent(in) :: file_id
         type (solnVector_t), intent(in) :: e
         integer, optional, intent(in) :: pol_index

         type (cvector), pointer :: vector

         integer :: pol_index_lcl

         integer (kind=HID_T) :: nx_dset_id, ny_dset_id, nz_dset_id
         integer (kind=HID_T) :: nxp1_dset_id, nyp1_dset_id, nzp1_dset_id

         integer (kind=HID_T) :: nx_dspace_id, ny_dspace_id, nz_dspace_id
         integer (kind=HID_T) :: nxp1_dspace_id, nyp1_dspace_id, nzp1_dspace_id

         integer (kind=HID_T) :: pol_str_dim_dspace_id, pol_str_dim_dset_id

         character (len=512) :: hdf5_version_str

         if (present(pol_index)) then
             pol_index_lcl = pol_index
         else
             pol_index_lcl = 1
         end if

         vector => e % pol(pol_index_lcl)

         ! Make a ONE dimension

         ! Make a dimension the size of our polorization string length (2 at the moment)
         call ModEM_HDF5_create_dataspace(1, (/int(2, kind=HSIZE_T)/), pol_str_dim_dspace_id)
         call ModEM_HDF5_create_dataset(file_id, 'POL_NAME_STR_LEN', H5T_NATIVE_INTEGER, pol_str_dim_dspace_id, pol_str_dim_dset_id)
         call ModEM_HDF5_make_dataset_pure_dimension(pol_str_dim_dset_id)
         call ModEM_HDF5_close_dataspace(pol_str_dim_dspace_id)
         call ModEM_HDF5_close_dataset(pol_str_dim_dset_id)

         ! Should we write the dimensions here?
         call ModEM_HDF5_create_dataspace(1, (/int(vector % nx, kind=HSIZE_T)/),   nx_dspace_id)
         call ModEM_HDF5_create_dataspace(1, (/int(vector % nx+1, kind=HSIZE_T)/), nxp1_dspace_id)
         call ModEM_HDF5_create_dataspace(1, (/int(vector % ny, kind=HSIZE_T)/),   ny_dspace_id)
         call ModEM_HDF5_create_dataspace(1, (/int(vector % ny+1, kind=HSIZE_T)/), nyp1_dspace_id)
         call ModEM_HDF5_create_dataspace(1, (/int(vector % nz, kind=HSIZE_T)/),   nz_dspace_id)
         call ModEM_HDF5_create_dataspace(1, (/int(vector % nz+1, kind=HSIZE_T)/), nzp1_dspace_id)

         call ModEM_HDF5_create_dataset(file_id, 'nx',   H5T_NATIVE_INTEGER, nx_dspace_id, nx_dset_id)
         call ModEM_HDF5_create_dataset(file_id, 'nxp1', H5T_NATIVE_INTEGER, nxp1_dspace_id, nxp1_dset_id)
         call ModEM_HDF5_create_dataset(file_id, 'ny',   H5T_NATIVE_INTEGER, ny_dspace_id, ny_dset_id)
         call ModEM_HDF5_create_dataset(file_id, 'nyp1', H5T_NATIVE_INTEGER, nyp1_dspace_id, nyp1_dset_id)
         call ModEM_HDF5_create_dataset(file_id, 'nz',   H5T_NATIVE_INTEGER, nz_dspace_id, nz_dset_id) 
         call ModEM_HDF5_create_dataset(file_id, 'nzp1', H5T_NATIVE_INTEGER, nzp1_dspace_id, nzp1_dset_id) 

         ! Make these 'Pure' NetCDF dimensions. A pure dimension is a dimension which just has a number
         ! in the variable section and not a defined variable.
         !
         ! Would it be good to include the dimension sizes here?
         call ModEM_HDF5_make_dataset_pure_dimension(nx_dset_id)
         call ModEM_HDF5_make_dataset_pure_dimension(nxp1_dset_id)
         call ModEM_HDF5_make_dataset_pure_dimension(ny_dset_id)
         call ModEM_HDF5_make_dataset_pure_dimension(nyp1_dset_id)
         call ModEM_HDF5_make_dataset_pure_dimension(nz_dset_id)
         call ModEM_HDF5_make_dataset_pure_dimension(nzp1_dset_id)

         call ModEM_HDF5_close_dataspace(nx_dspace_id)
         call ModEM_HDF5_close_dataspace(nxp1_dspace_id)
         call ModEM_HDF5_close_dataspace(ny_dspace_id)
         call ModEM_HDF5_close_dataspace(nyp1_dspace_id)
         call ModEM_HDF5_close_dataspace(nz_dspace_id)
         call ModEM_HDF5_close_dataspace(nzp1_dspace_id)

         call ModEM_HDF5_close_dataset(nx_dset_id)
         call ModEM_HDF5_close_dataset(nxp1_dset_id)
         call ModEM_HDF5_close_dataset(ny_dset_id)
         call ModEM_HDF5_close_dataset(nyp1_dset_id)
         call ModEM_HDF5_close_dataset(nz_dset_id)
         call ModEM_HDF5_close_dataset(nzp1_dset_id)

     end subroutine write_solnVector_dimensions_hdf5

     subroutine write_solnVector_vars_hdf5(file_id, e, pol_index)
         ! Todo: pass in either a file_id, or an fname?
         ! need to write this into a group so that we can
         ! easily create the solnVector_MTX variable.

         ! Each SolnVector creates its own group - We should use the period for
         ! the group name...

         implicit none

         integer (kind=HID_T), intent(in) :: file_id
         type (solnVector_t), intent(in) :: e
         integer, optional, intent(in) :: pol_index

         integer :: pol_index_lcl
         integer :: pol_mode

         integer (HSIZE_T) :: dims_mem(4)

         type (cvector), pointer :: vector

         integer (kind=HID_T) :: xreal_dset_id, yreal_dset_id, zreal_dset_id
         integer (kind=HID_T) :: ximag_dset_id, yimag_dset_id, zimag_dset_id
         integer (kind=HID_T) :: x_mem_space_id, y_mem_space_id, z_mem_space_id
         integer (kind=HID_T) :: x_dspace_id, y_dspace_id, z_dspace_id
         integer (kind=HID_T) :: root_group_id
         integer (kind=HID_T) :: tx_group_id
         integer (kind=HID_T) :: tx_dspace_id, tx_dset_id
         integer (kind=HID_T) :: pol_dspace_id, pol_dset_id
         integer (kind=HID_T) :: pol_str_dspace_id, pol_str_dset_id
         integer (kind=HID_T) :: omega_dspace_id, omega_dset_id

         character (len=512) :: esoln_group_name
         logical ::  file_exists
         
         if (present(pol_index)) then
             pol_index_lcl = pol_index
         else
             pol_index_lcl = 1
         end if

         vector => e % pol(pol_index_lcl)

         ! In MPI workers set_e_soln stores mode Pol_index(k) in slot k, so label by Pol_index
         pol_mode = e % Pol_index(pol_index_lcl)

         ! Create group name
         esoln_group_name = construct_esoln_group_name(e%tx, trim(e % pol_name(pol_mode)))
         call ModEM_HDF5_create_group(file_id, trim(esoln_group_name), tx_group_id)

         ! Write the transmitter's period as a variable
         call ModEM_HDF5_create_scalar_dataspace(tx_dspace_id)
         call ModEM_HDF5_create_dataset(tx_group_id, 'period', H5T_NATIVE_DOUBLE, tx_dspace_id, tx_dset_id)
         call ModEM_HDF5_write_dataset(tx_dset_iD, txDict(e % tx) % period)
         call ModEM_HDF5_close_dataset(tx_dset_id)
         call ModEM_HDF5_close_dataspace(tx_dspace_id)

         call ModEM_HDF5_create_scalar_dataspace(tx_dspace_id)
         call ModEM_HDF5_create_dataset(tx_group_id, 'tx', H5T_NATIVE_INTEGER, tx_dspace_id, tx_dset_id)
         call ModEM_HDF5_write_dataset(tx_dset_iD, e % tx)
         call ModEM_HDF5_close_dataset(tx_dset_id)
         call ModEM_HDF5_close_dataspace(tx_dspace_id)

         ! Write the transmitter's period as a integer variable
         call ModEM_HDF5_create_scalar_dataspace(pol_dspace_id)
         call ModEM_HDF5_create_dataset(tx_group_id, 'polarization', H5T_NATIVE_INTEGER, pol_dspace_id, pol_dset_id)
         call ModEM_HDF5_write_dataset(pol_dset_id, pol_mode)
         call ModEM_HDF5_close_dataspace(pol_dspace_id)
         call ModEM_HDF5_close_dataset(pol_dset_id)

         ! Write Omega
         call ModEM_HDF5_create_scalar_dataspace(omega_dspace_id)
         call ModEM_HDF5_create_dataset(tx_group_id, 'omega', H5T_NATIVE_DOUBLE, omega_dspace_id, omega_dset_id)
         call ModEM_HDF5_write_dataset(omega_dset_id, txDict(e % tx) % omega)
         call ModEM_HDF5_close_dataspace(omega_dspace_id)
         call ModEM_HDF5_close_dataset(omega_dset_id)

         ! Write the transmitter's polarization as a string variable
         call ModEM_HDF5_add_string_variable(tx_group_id, 'polarization_str', trim(e % pol_name(pol_mode)))
         ! TODO: Fix this
         !call ModEM_HDF5_attach_dim(file_id, 'POL_NAME_STR_LEN', tx_group_id, 'polarization_str', 1)

         ! Creat tt he dataspace that will resprent what the arrays will look like in the will look like
         call ModEM_HDF5_create_dataspace(rank(vector % x), (/shape(vector % x, kind=HSIZE_T)/), x_dspace_id)
         call ModEM_HDF5_create_dataspace(rank(vector % y), (/shape(vector % y, kind=HSIZE_T)/), y_dspace_id)
         call ModEM_HDF5_create_dataspace(rank(vector % z), (/shape(vector % z, kind=HSIZE_T)/), z_dspace_id)

         !
         ! X Arrays
         !
         dims_mem = [2_HSIZE_T, size(vector%x, 1, kind=HSIZE_T), size(vector % x, 2, kind=HSIZE_T), size(vector%x, 3, kind=HSIZE_T)]
         call ModEM_HDF5_create_dataspace(size(dims_mem), dims_mem, x_mem_space_id)
         call ModEM_HDF5_create_complex_dataset(tx_group_id, "x_real", "x_imag", x_dspace_id, xreal_dset_id, ximag_dset_id)
         call MOdEM_HDF5_write_dataset(xreal_dset_id, ximag_dset_id, vector % x, x_mem_space_id, x_dspace_id)

         ! Attach dimensions to xreal and ximag
         call ModEM_HDF5_attach_dim(file_id, 'nx', xreal_dset_id, 3)
         call ModEM_HDF5_attach_dim(file_id, 'nyp1', xreal_dset_id, 2)
         call ModEM_HDF5_attach_dim(file_id, 'nzp1', xreal_dset_id, 1)

         call ModEM_HDF5_attach_dim(file_id, 'nx', ximag_dset_id, 3)
         call ModEM_HDF5_attach_dim(file_id, 'nyp1', ximag_dset_id, 2)
         call ModEM_HDF5_attach_dim(file_id, 'nzp1', ximag_dset_id, 1)

         !
         ! Y Arrays
         !
         dims_mem = [2_HSIZE_T, size(vector % y, 1, kind=HSIZE_T), size(vector % y, 2, kind=HSIZE_T), size(vector % y, 3, kind=HSIZE_T)]
         call ModEM_HDF5_create_dataspace(size(dims_mem), dims_mem, y_mem_space_id)

         call ModEM_HDF5_create_complex_dataset(tx_group_id, "y_real", "y_imag", y_dspace_id, yreal_dset_id, yimag_dset_id)
         call MOdEM_HDF5_write_dataset(yreal_dset_id, yimag_dset_id, vector % y, y_mem_space_id, y_dspace_id)

         call ModEM_HDF5_attach_dim(file_id, 'nxp1', yreal_dset_id, 3)
         call ModEM_HDF5_attach_dim(file_id, 'ny', yreal_dset_id, 2)
         call ModEM_HDF5_attach_dim(file_id, 'nzp1', yreal_dset_id, 1)

         call ModEM_HDF5_attach_dim(file_id, 'nxp1', yimag_dset_id, 3)
         call ModEM_HDF5_attach_dim(file_id, 'ny', yimag_dset_id, 2)
         call ModEM_HDF5_attach_dim(file_id, 'nzp1', yimag_dset_id, 1)

         !
         ! Z Arrays
         !
         dims_mem = [2_HSIZE_T, size(vector % z, 1, kind=HSIZE_T), size(vector % z, 2, kind=HSIZE_T), size(vector % z, 3, kind=HSIZE_T)]
         call ModEM_HDF5_create_dataspace(size(dims_mem), dims_mem, z_mem_space_id)

         call ModEM_HDF5_create_complex_dataset(tx_group_id, "z_real", "z_imag", z_dspace_id, zreal_dset_id, zimag_dset_id)
         call MOdEM_HDF5_write_dataset(zreal_dset_id, zimag_dset_id, vector % z, z_mem_space_id, z_dspace_id)

         call ModEM_HDF5_attach_dim(file_id, 'nxp1', zreal_dset_id, 3)
         call ModEM_HDF5_attach_dim(file_id, 'nyp1', zreal_dset_id, 2)
         call ModEM_HDF5_attach_dim(file_id, 'nz', zreal_dset_id, 1)

         call ModEM_HDF5_attach_dim(file_id, 'nxp1', zimag_dset_id, 3)
         call ModEM_HDF5_attach_dim(file_id, 'nyp1', zimag_dset_id, 2)
         call ModEM_HDF5_attach_dim(file_id, 'nz', zimag_dset_id, 1)

         call ModEM_HDF5_close_dataset(xreal_dset_id)
         call ModEM_HDF5_close_dataset(ximag_dset_id)
         call ModEM_HDF5_close_dataspace(x_dspace_id)
         call ModEM_HDF5_close_dataspace(x_mem_space_id)

         call ModEM_HDF5_close_dataset(yreal_dset_id)
         call ModEM_HDF5_close_dataset(yimag_dset_id)
         call ModEM_HDF5_close_dataspace(y_dspace_id)
         call ModEM_HDF5_close_dataspace(y_mem_space_id)

         call ModEM_HDF5_close_dataset(zreal_dset_id)
         call ModEM_HDF5_close_dataset(zimag_dset_id)
         call ModEM_HDF5_close_dataspace(z_dspace_id)
         call ModEM_HDF5_close_dataspace(z_mem_space_id)

         call ModEM_HDF5_close_group(tx_group_id)

     end subroutine write_solnVector_vars_hdf5

     subroutine write_solnVectorMTX_HDF5(eAll, fname)

         implicit none

         type(solnVectorMTX_t), intent(inout)  :: eAll
         character (len=*), intent(in) :: fname

         integer :: iTx, iPol
         integer (kind=HID_T) :: file_id, grid_gid
         integer (kind=HID_T) :: ntx_dspace_id, ntx_dset_id


         ! Check if eAll is allocated
         if (.not. eAll % allocated) then
             call errStop("ERROR: solnVectorMTX_t (argument eAll) msut be allocated before calling write_solnVector_MTX_HDF5")
         end if

         ! Open a file
         call ModEM_HDF5_create_file(trim(fname), H5F_ACC_TRUNC_F, file_id)
         call write_solnVector_attributes(file_id)

         ! Use a single solns for the dimensions
         call write_solnVector_dimensions_hdf5(file_id, eAll % solns(1), 1)

         ! We normally do not write out the grid_spacing for the Model param files,
         ! instead, we calculated it after we read in the cell centers (at least with HDF5)
         ! However, the binary/ASCII versions do write out the grid spacing, so lets do the same.
         !
         ! Perhaps if there is a need for the future, we update this code to calculate the grid
         ! spacing on the fly.
         call write_geometry_hdf5(file_id, eAll % solns(1) % grid)
         call write_gridSpacing_hdf5(file_id, eAll % solns(1) % grid)

         ! Write the number of transmitters
         call ModEM_HDF5_create_scalar_dataspace(nTx_dspace_id)
         call ModEM_HDF5_create_dataset(file_id, 'nTx', H5T_NATIVE_INTEGER, ntx_dspace_id, ntx_dset_id)
         call ModEM_HDF5_write_dataset(ntx_dset_id, eAll % nTx)
         call ModEM_HDF5_make_dataset_pure_dimension(ntx_dset_id)
         call ModEM_HDF5_close_dataset(ntx_dset_id)
         call ModEM_HDF5_close_dataspace(ntx_dspace_id)

         do iTx = 1, eAll % nTx
            do iPol = 1, eAll % solns(iTx) % nPol
                call write_solnVector_vars_hdf5(file_id, eAll % solns(iTx), iPol)
            end do
         end do

         call ModEM_HDF5_close_file(file_id)

     end subroutine write_solnVectorMTX_HDF5

     function construct_esoln_group_name(iTx, pol_name) result(fname)

         implicit none
         integer, intent(in) :: iTx
         character(len=*), intent(in) :: pol_name
         character(len=512)  :: fname

         write(fname, '(A, I4.4, A, A)') 'iTx.', iTx, '.', trim(pol_name)

     end function construct_esoln_group_name


     subroutine read_solnVectorMTX_hdf5(grid, eAll, fname)

         use iso_c_binding, only : c_ptr, c_loc, c_funptr

         implicit none

         type (grid_t), intent(inout) :: grid
         type (solnVectorMTX_t), intent(inout) :: eAll
         character (len=*), intent(in) :: fname

         integer (kind=HID_T) :: file_id, nTx_dset_id
         integer :: nTx, iTx

         ! Open the HDF5 file
         call ModEM_HDF5_open_file(fname, H5F_ACC_RDONLY_F, file_id)

         ! Read the grid from the file if its present..
         if (grid % allocated) then
             call deall_grid(grid)
         end if
         call read_geometry_hdf5(file_id, grid)
         call read_gridSpacing_hdf5(file_id, grid)
         call setup_grid(grid)

         ! Read the number of transmitters from the file..
         call ModEM_HDF5_open_dataset(file_id, 'nTx', nTx_dset_id)
         call ModEM_HDF5_read_dataset(nTx_dset_id, nTx)
         call ModEM_HDF5_close_dataset(nTx_dset_id)

         ! Allocate the eAll:
         call create_solnVectorMTX(nTx,eAll)
         do iTx=1,nTx
            call create_solnVector(grid, iTx, eAll % solns(iTx))
         end do		  

         ! Read each esoln group by using an interation
         call read_solnVector_groups(file_id, eALl=eAll)

         call ModEM_HDF5_close_file(file_id)

     end subroutine read_solnVectorMTX_hdf5

     subroutine read_solnVector_groups(file_id, e, eAll, pol_index)
         ! The HDF5 solution vectors will have at least one group for each period
         ! with the names in the form of: itx.nnnn.Ex/Ey. We may have all of them, in
         ! case of the solution vector MTX. Thus we really don't know how many we have.
         !
         ! Thus, we can use this function to read n number of solution vectors using
         ! HDF5 iteration mechanism.
         !
         ! When calling this function, you should either pass in e, or eAll, but
         ! not both. Furthermore, either of these two types should be completely
         ! allocated.
         !
         ! This function will then read in the solnVector groups into the
         ! appropriate type you pass in.

         use iso_c_binding, only : c_ptr, c_f_pointer, c_funloc

         implicit none

         integer (kind=HID_T), intent(in) :: file_id
         type(solnVector_t), optional, target, intent(inout)  :: e
         type(solnVectorMTX_t), optional, target, intent(inout)  :: eAll
         integer, optional, intent(in) :: pol_index

         type (c_ptr) :: ptr
         type (c_funptr) :: funptr

         integer :: hdferr
         integer :: return_value
         integer (kind=HSIZE_T) :: idx 
         type(soln_group_iter_type), target :: soln_group_iter

         integer :: iTx, iPol

         if (present(eAll) .and. .not. present(e)) then
            soln_group_iter % vector => null()
            soln_group_iter % vector_mtx => eAll
         else if (present(e) .and. .not. present(eAll)) then 
            soln_group_iter % vector => e
            soln_group_iter % vector_mtx => null()
         else
            write(0,*) 'Error: When calling read_solnVector_MTX_blocks you must pass in either '
            write(0,*) 'Error: a solnVector_t (e) or solnVectorMTX_t (eAll), but not both!'
            call ModEM_abort()
         end if

         if (present(pol_index)) then
            soln_group_iter % pol_index = pol_index
         end if

         idx = 0
         funptr = c_funloc(read_solnVector_HDF5_group_callback)
         ptr = c_loc(soln_group_iter)
         call h5literate_f(file_id, H5_INDEX_NAME_F, H5_ITER_NATIVE_F, idx, funptr, ptr, return_value, hdferr)

     end subroutine read_solnVector_groups

     integer function read_solnVector_HDF5_group_callback(loc_id, name, info, soln_group_iter_ptr) bind(c)
         ! This function should never be called directly. Instead, you should call
         ! read_solnVector_groups instead. This function is only intended to be called by
         ! h5literate_f, which is a HDF5 routine to iterate through locations.

         ! This function is handy, as it can read solnVectors associated with a SolnVectorMTX
         ! or just a single solnVector.
         !
         ! See read_solnVector_groups for more details.

         use iso_c_binding, only : c_ptr, c_null_char, c_f_pointer

         implicit none

         integer (kind=HID_T), value:: loc_id
         character(len=1), dimension(1:25) :: name ! must have LEN=1 for bind(C) strings
         type (c_ptr) :: info
         type (c_ptr), value :: soln_group_iter_ptr

         type (soln_group_iter_type), pointer :: soln_group_iter
         type(h5o_info_t) :: oinfo
         character(len=256) :: f_name
         integer :: i
         integer :: hdferr

         integer (kind=HID_T) :: pol_dset_id
         integer (kind=HID_T) :: pol_dspace_id
         integer :: pol_idx

         integer (kind=HID_T) :: tx_dset_id
         integer (kind=HID_T) :: tx_dspace_id
         integer :: tx

         integer (kind=HID_T) :: nx_dspace_id, nxp1_dspace_id
         integer (kind=HID_T) :: nx_dset_id, nxp1_dset_id
         integer (kind=HID_T) :: ny_dset_id, nyp1_dset_id
         integer (kind=HID_T) :: ny_dspace_id, nyp1_dspace_id
         integer (kind=HID_T) :: nz_dset_id, nzp1_dset_id
         integer (kind=HID_T) :: nz_dspace_id, nzp1_dspace_id
         integer (kind=HID_T) :: x_mem_space_id, y_mem_space_id, z_mem_space_id

         integer (kind=HID_T) :: x_real_dset_id, x_imag_dset_id
         integer (kind=HID_T) :: x_real_dspace_id, x_imag_dspace_id
         integer (kind=HSIZE_T), pointer :: x_dims

         integer (kind=HID_T) :: y_real_dset_id, y_imag_dset_id
         integer (kind=HID_T) :: y_real_dspace_id, y_imag_dspace_id
         integer (kind=HSIZE_T), pointer :: y_dims

         integer (kind=HID_T) :: z_real_dset_id, z_imag_dset_id
         integer (kind=HID_T) :: z_real_dspace_id, z_imag_dspace_id
         integer (kind=HSIZE_T), pointer :: z_dims

         integer (kind=HSIZE_T) :: nx, nxp1
         integer (kind=HSIZE_T) :: ny, nyp1
         integer (kind=HSIZE_T) :: nz, nzp1

         integer (kind=HID_T) :: group_id

         integer (HSIZE_T) :: dims_mem(4)

         logical :: reading_vector, reading_mtx
         integer :: mtx_idx
         integer :: tx_index

         type (solnVector_t), pointer :: this_soln => null()

         call c_f_pointer(soln_group_iter_ptr, soln_group_iter)

         reading_vector = associated(soln_group_iter % vector)
         reading_mtx = associated(soln_group_iter % vector_mtx)

         if (reading_vector .and. reading_mtx) then
            call errStop('Can only read either a solnVectorMTX or a solnVector, but not both!')
         end if

         f_name = ""
         do i = 1, len(f_name)
            if (name(i) == c_null_char) exit
            f_name(i:i) = name(i)
         end do

         ! Get info about the location, to see if it is a group or not...
         call h5oget_info_by_name_f(loc_id, trim(f_name), oinfo, hdferr)
         ! Skip this item if it is not a group
         if (oinfo % type /= H5O_TYPE_GROUP_F) then
            read_solnVector_HDF5_group_callback = 0
            return
         end if

         ! Skip this group if it does not start with 'iTx.'
         if (index(f_name, 'iTx.') /= 1) then
            read_solnVector_HDF5_group_callback = 0
            return
         end if

         ! Read the polarization and the transmitter (tx)
         call ModEM_hdf5_open_dataset(loc_id, trim(f_name)//'/polarization', pol_dset_id)
         call ModEM_HDF5_read_dataset(pol_dset_id, pol_idx)
         call ModEM_HDF5_close_dataset(pol_dset_id)

         ! Read the TX index of this group, this will inform us where we should read 
         ! this vector into (if we are reading into a solnVectorMTX)
         call ModEM_hdf5_open_dataset(loc_id, trim(f_name)//'/tx', tx_dset_id)
         call ModEM_HDF5_read_dataset(tx_dset_id, mtx_idx)
         call ModEM_HDF5_close_dataset(tx_dset_id)

         ! We can use some pointers to read into the correct place.
         ! This function will always only read one solnVector at a time!
         if (reading_mtx) then
            this_soln => soln_group_iter % vector_mtx % solns(mtx_idx)
         end if 

         if (reading_vector) then
            this_soln => soln_group_iter % vector
            if (soln_group_iter % pol_index > 0) then
               pol_idx = soln_group_iter % pol_index
            end if
         end if

         call ModEM_hdf5_open_dataset(loc_id, 'nx', nx_dset_id)
         call ModEM_HDF5_get_dataspace(nx_dset_id, nx_dspace_id)
         call ModEM_hdf5_get_dataspace_size(nx_dspace_id, nx)

         call ModEM_hdf5_open_dataset(loc_id, 'nxp1', nxp1_dset_id)
         call ModEM_HDF5_get_dataspace(nxp1_dset_id, nxp1_dspace_id)
         call ModEM_hdf5_get_dataspace_size(nxp1_dspace_id, nxp1)

         call ModEM_hdf5_open_dataset(loc_id, 'ny', ny_dset_id)
         call ModEM_HDF5_get_dataspace(ny_dset_id, ny_dspace_id)
         call ModEM_hdf5_get_dataspace_size(ny_dspace_id, ny)

         call ModEM_hdf5_open_dataset(loc_id, 'nyp1', nyp1_dset_id)
         call ModEM_HDF5_get_dataspace(nyp1_dset_id, nyp1_dspace_id)
         call ModEM_hdf5_get_dataspace_size(nyp1_dspace_id, nyp1)

         call ModEM_hdf5_open_dataset(loc_id, 'nz', nz_dset_id)
         call ModEM_HDF5_get_dataspace(nz_dset_id, nz_dspace_id)
         call ModEM_hdf5_get_dataspace_size(nz_dspace_id, nz)

         call ModEM_hdf5_open_dataset(loc_id, 'nzp1', nzp1_dset_id)
         call ModEM_HDF5_get_dataspace(nzp1_dset_id, nzp1_dspace_id)
         call ModEM_hdf5_get_dataspace_size(nzp1_dspace_id, nzp1)

         call ModEM_HDF5_close_dataspace(nx_dspace_id)
         call ModEM_HDF5_close_dataspace(nxp1_dspace_id)
         call ModEM_HDF5_close_dataspace(ny_dspace_id)
         call ModEM_HDF5_close_dataspace(nyp1_dspace_id)
         call ModEM_HDF5_close_dataspace(nz_dspace_id)
         call ModEM_HDF5_close_dataspace(nzp1_dspace_id)

         call ModEM_HDF5_close_dataset(nx_dset_id)
         call ModEM_HDF5_close_dataset(nxp1_dset_id)
         call ModEM_HDF5_close_dataset(ny_dset_id)
         call ModEM_HDF5_close_dataset(nyp1_dset_id)
         call ModEM_HDF5_close_dataset(nz_dset_id)
         call ModEM_HDF5_close_dataset(nzp1_dset_id)

         ! Open the group then read the x, y, and z arrays from it
         call ModEM_HDF5_open_group(loc_id, trim(f_name), group_id)

         ! We write out the x, y and z arryas as two seperate arrays. HDF5 did not have
         ! a complex datatype until HDF5v2, so this will give us some better compatiability.
         ! 
         ! Too read in the arrays, we will need to tell HDF5 the memory layout of our array,
         ! This is dims_mem. Creating an HDF5 dataspace from this, we can pass it to
         ! ModEM_HDF5_read_dataset_complex_real, which will atomatically read the two
         ! in file arrays into memory appropriately.

         !
         ! Read x_real and x_imag
         !
         dims_mem = [2_HSIZE_T, nx, nyp1, nzp1]
         call ModEM_HDF5_create_dataspace(size(dims_mem), dims_mem, x_mem_space_id)
         call ModEM_HDF5_open_dataset(group_id, 'x_real', x_real_dset_id)
         call ModEM_HDF5_get_dataspace(x_real_dset_id, x_real_dspace_id)
         call ModEM_HDF5_open_dataset(group_id, 'x_imag', x_imag_dset_id)

         call ModEM_HDF5_read_dataset_complex_real(x_real_dset_id, x_imag_dset_id, this_soln % pol(pol_idx) % x, x_mem_space_id, x_real_dspace_id)

         call ModEM_HDF5_close_dataset(x_real_dset_id)
         call ModEM_HDF5_close_dataset(x_imag_dset_id)
         call ModEM_HDF5_close_dataspace(x_real_dspace_id)
         call ModEM_HDF5_close_dataspace(x_mem_space_id)

         !
         ! Read y_real and y_imag
         !
         dims_mem = [2_HSIZE_T, nxp1, ny, nzp1]
         call ModEM_HDF5_create_dataspace(size(dims_mem), dims_mem, y_mem_space_id)
         call ModEM_HDF5_open_dataset(group_id, 'y_real', y_real_dset_id)
         call ModEM_HDF5_get_dataspace(y_real_dset_id, y_real_dspace_id)
         call ModEM_HDF5_open_dataset(group_id, 'y_imag', y_imag_dset_id)

         call ModEM_HDF5_read_dataset_complex_real(y_real_dset_id, y_imag_dset_id, this_soln % pol(pol_idx) % y, y_mem_space_id, y_real_dspace_id)

         call ModEM_HDF5_close_dataset(y_real_dset_id)
         call ModEM_HDF5_close_dataset(y_imag_dset_id)
         call ModEM_HDF5_close_dataspace(y_real_dspace_id)
         call ModEM_HDF5_close_dataspace(y_mem_space_id)

         !
         ! Read z_real and z_imag
         !
         dims_mem = [2_HSIZE_T, nxp1, nyp1, nz]
         call ModEM_HDF5_create_dataspace(size(dims_mem), dims_mem, z_mem_space_id)
         call ModEM_HDF5_open_dataset(group_id, 'z_real', z_real_dset_id)
         call ModEM_HDF5_get_dataspace(z_real_dset_id, z_real_dspace_id)
         call ModEM_HDF5_open_dataset(group_id, 'z_imag', z_imag_dset_id)

         call ModEM_HDF5_read_dataset_complex_real(z_real_dset_id, z_imag_dset_id, this_soln % pol(pol_idx) % z, z_mem_space_id, z_real_dspace_id)

         call ModEM_HDF5_close_dataset(z_real_dset_id)
         call ModEM_HDF5_close_dataset(z_imag_dset_id)
         call ModEM_HDF5_close_dataspace(z_real_dspace_id)
         call ModEM_HDF5_close_dataspace(z_mem_space_id)

         call ModEM_HDF5_close_group(group_id)

         ! Return value - 0 - continues to the next iteration, 1 stops
         ! see H5Literate_f documentation.
         read_solnVector_HDF5_group_callback = 0

     end function read_solnVector_HDF5_group_callback

#endif

     !**********************************************************************
     function does_esoln_file_exist(e, prefix, pol_index, ftype) result(file_exists)

         implicit none

         type (solnVector_t), intent(in) :: e
         character(len=*), intent(in) :: prefix
         integer, optional, intent(in) :: pol_index
         character (len=512) :: fname
         character (len=10), intent(in), optional :: ftype
         logical :: file_exists

         character (len=10) :: ftype_lcl
         integer :: pol_index_lcl

         if (present(pol_index)) then
             pol_index_lcl = pol_index
         else
             pol_index_lcl = 1
         end if

         if (present(ftype)) then
             ftype_lcl = ftype
         else
             ftype_lcl = 'binary'
         end if

         if (.not. e % allocated) then
             write(0,*) "ERROR: solnVector_t (argument e) msut be allocated before calling does_esoln_file_eixst"
             write(0,*) "ERROR: Allocate it by calling `create_solnVector` first"
             call ModEM_abort()
         end if

         if (ftype == 'binary' .or. ftype == 'ascii') then
             fname = construct_esoln_fname(prefix, e % tx, trim(e % pol_name(pol_index_lcl)), '.cvec')
         else if (ftype == 'HDF5') then
             fname = construct_esoln_fname(prefix, e % tx, trim(e % pol_name(pol_index_lcl)), '.h5')
         end if

         inquire(file=trim(fname), exist=file_exists)

     end function does_esoln_file_exist

     !**********************************************************************
     function construct_esoln_fname(prefix, iTx, pol_name, ext) result(fname)

       implicit none

       character(len=*), intent(in) :: prefix
       integer, intent(in) :: iTx
       character(len=*), intent(in) :: pol_name
       character(len=*), intent(in) :: ext ! File extension
       character(len=512)  :: fname

       write(fname, '(A, A, I4.4, A, A, A)') trim(prefix), '.iTx.', iTx, '.', trim(pol_name), trim(ext)

     end function construct_esoln_fname

!**********************************************************************
!           Basic solnVectorMTX methods
!**********************************************************************

   subroutine create_solnVectorMTX(nTx,eAll)

      integer, intent(in)               :: nTx
      type(solnVectorMTX_t), intent(inout)  :: eAll

      !  local variables
      integer                           :: istat

      if (eAll%allocated) then
         if (eAll%nTx == nTx) then
            ! do nothing
            return
         else
            call deall_solnVectorMTX(eAll)
         end if
      end if

      eAll%nTx = nTx
      allocate(eAll%solns(nTx), STAT=istat)
      eAll%allocated = .true.

   end subroutine create_solnVectorMTX

   !**********************************************************************
   subroutine deall_solnVectorMTX(eAll)

      type(solnVectorMTX_t), intent(inout)     :: eAll

      !  local variables
      integer                           :: j, istat

      if (eAll%allocated) then
        do j = 1,eAll%nTx
          call deall_solnVector(eAll%solns(j))
        end do
      end if

      if (associated(eAll%solns)) deallocate(eAll%solns, STAT=istat)
      eAll%nTx = 0
      eAll%allocated = .false.

   end subroutine deall_solnVectorMTX

   !************************************************************
   subroutine copy_solnVectorMTX(eOut,eIn)

       !  3D  version
       implicit none
       type (solnVectorMTX_t), intent(in)	:: eIn
       type (solnVectorMTX_t), intent(inout)	:: eOut

       ! local variables
       integer				:: j

       if (.not. eIn%allocated) then
         call errStop('input multi-transmitter EM soln not allocated yet in copy_solnVectorMTX')
       endif

       call create_solnVectorMTX(eIn%nTx,eOut)

       do j = 1,eIn%nTx
         if (eIn%solns(j)%allocated) then
            eOut%solns(j) = eIn%solns(j)
         else
            eOut%solns(j)%allocated = .false.
         end if
       end do

       eOut%allocated = eIn%allocated

       !if (eIn%temporary) then
       !   call deall_solnVectorMTX(eIn)
       !endif

   end subroutine copy_solnVectorMTX

   ! **********************************************************************
   ! * Creates a random perturbation in the EM soln - used for testing
   subroutine random_solnVectorMTX(eAll,eps)

        implicit none
        type (solnVectorMTX_t), intent(inout)            :: eAll
        real (kind=prec), intent(in), optional           :: eps
        ! local
        integer     :: j,k

        if (.not. eAll%allocated) then
          call errStop('EM solution not allocated in random_solnVectorMTX')
        elseif (present(eps)) then
          do j = 1,eAll%nTx
            call random_solnVector(eAll%solns(j),eps)
          end do
        else
          do j = 1,eAll%nTx
            call random_solnVector(eAll%solns(j),0.05*ONE)
          end do
        end if

   end subroutine random_solnVectorMTX

   !**********************************************************************
   subroutine getBC_solnVectorMTX(eAll,bAll)

      type(solnVectorMTX_t), intent(in)    :: eAll
      type(rhsVectorMTX_t), intent(inout)  :: bAll

      !  local variables
      integer                           :: j,istat

      if (.not. eAll%allocated) then
          call errStop('EM solution not allocated in getBC_solnVectorMTX')
      end if

      call create_rhsVectorMTX(eAll%nTx,bAll)
      do j = 1,eAll%nTx
          call getBC_solnVector(eAll%solns(j),bAll%combs(j))
      end do

   end subroutine getBC_solnVectorMTX

   !**********************************************************************
   subroutine count_solnVectorMTX(eAll,nTx_nPol)

      type(solnVectorMTX_t), intent(in)    :: eAll
      integer, intent(inout)               :: nTx_nPol

      !  local variables
      integer                           :: j,istat

      if (.not. eAll%allocated) then
          call errStop('EM solution not allocated in count_solnVectorMTX')
      end if

      nTx_nPol = 0
      do j = 1,eAll%nTx
          nTx_nPol = nTx_nPol + eAll%solns(j)%nPol
      end do

   end subroutine count_solnVectorMTX

!**********************************************************************
!           Basic sparseVector methods
!**********************************************************************
!    don't really use linear combinations ... so not implemented

    subroutine create_sparseVector(grid,iTx,LC,nCoeff)

      !  generic routine for creating the sparseVector type for 3D problems:
      !  number of polarization obtained from the transmitter dictionary

       implicit none
       type(grid_t), intent(in), target	    :: grid
       integer, intent(in)                  :: iTx
       type (sparseVector_t), intent(inout)		:: LC
       integer, intent(in), optional		:: nCoeff

       ! local variables
       integer				:: nc,k,istat

       if (present(nCoeff)) then
          nc = nCoeff
       else
          nc = 0 ! will reallocate memory later in the program
       end if

       if (LC%allocated) then
          ! it is safest and quite efficient to reallocate sparse vectors
          call deall_sparseVector(LC)
       end if

       LC%nPol = txDict(iTx)%nPol
       allocate(LC%L(LC%nPol), STAT=istat)
       do k = 1,LC%nPol
          call create_sparsevecc(nc,LC%L(k),EDGE)
       enddo

       LC%nCoeff = nc
       LC%grid => grid
       LC%tx = iTx
	   LC%allocated = .true.

    end subroutine create_sparseVector

    !************************************************************
    subroutine deall_sparseVector(LC)

      ! 3D version
      type (sparseVector_t), intent(inout)   	:: LC

      ! local variables
      integer				:: k,istat

      if (associated(LC%L)) then
         do k = 1,LC%nPol
            call deall_sparsevecc(LC%L(k))
         enddo
         deallocate(LC%L, STAT=istat)
         nullify(LC%grid)
      endif

   end subroutine deall_sparseVector

   !************************************************************
   subroutine copy_sparseVector(eOut,eIn)

       !  3D  version
       implicit none
       type (sparseVector_t), intent(in)	:: eIn
       type (sparseVector_t), intent(inout)	:: eOut

       ! local variables
       integer				:: k

       if (.not. eIn%allocated) then
         call errStop('input EM sparse vector not allocated yet in copy_sparseVector')
       endif

       call create_sparseVector(eIn%grid,eIn%tx,eOut,eIn%nCoeff)

       do k = 1,eIn%nPol
          call copy_sparsevecc(eOut%L(k),eIn%L(k))
       enddo

       eOut%allocated = eIn%allocated

       !if (eIn%temporary) then
       !   call deall_sparseVector(eIn)
       !endif

   end subroutine copy_sparseVector

   ! **********************************************************************
   ! * Creates a random perturbation in the EM sparse soln - used for testing
   subroutine random_sparseVector(e,eps)

        implicit none
        type (sparseVector_t), intent(inout)             :: e
        real (kind=prec), intent(in), optional           :: eps
        ! local
        integer     :: j,k

        if (.not. e%allocated) then
          call errStop('EM sparse vector not allocated in random_sparseVector')
        elseif (present(eps)) then
          do k = 1,e%nPol
            call random_sparsevecc(e%L(k),eps)
          end do
        else
          do k = 1,e%nPol
            call random_sparsevecc(e%L(k),0.05*ONE)
          end do
        end if

   end subroutine random_sparseVector

!**********************************************************************
!           combined solnVector/sparseVector methods
!**********************************************************************
!  subroutine add_sparseVsolnV(cs,SV,FV)  does not appear to be needed

   function dotProd_sparseVsolnV(SV,FV,Conj_Case) result(c)

       type (sparseVector_t), intent(in)             :: SV  ! sparse vector
       type (solnVector_t), intent(in)               :: FV  ! full vector
       logical, intent(in)                     :: conj_Case ! = .true.
       complex(kind=prec)		:: c
       integer					:: k

       c = C_ZERO
       if(conj_case) then
          do k = 1,SV%nPol
             c = c + dotProd_scvector_f(SV%L(k),FV%pol(k))
          enddo
       else
          do k = 1,SV%nPol
             c = c + dotProd_noConj_scvector_f(SV%L(k),FV%pol(k))
          enddo
       endif

   end function dotProd_sparseVsolnV


!**********************************************************************
!           RHS methods
!**********************************************************************
     !  allocates and initializes arrays for the "rhs" structure
     !   set pointer to grid before calling
     !   NO gridType needed for 3DMT

     subroutine create_RHS(grid,iTx,b)
     !   3D version  ...
     !     does not create sparse vectors if sparsesource = .true.
     !       (this would in any event require knowing number of
     !         non-zero coefficients to allow for)
		 ! NOTE: Does not do anything if b%allocated is .true.

       type(grid_t), intent(in),target	:: grid
       integer, intent(in)              :: iTx
       type (RHS_t), intent(inout)   	:: b

			 if (b%allocated) then
					! do nothing - exit the create subroutine
					!return        !NM: In case of MT and CSEM we need to create b for b%nonzero_source
			 endif

       if (b%nonzero_BC) then
          ! create boundary condition data structures for each polarization
          !  NOTE: get rid of "used for" in BC type def
          call create_cboundary(grid,b%bc)
          b%allocated = .true.
       endif

       if (b%nonzero_source) then
          if(b%sparse_source) then
            !   can't create sparse vector without knowing how
            !    many components it has; nothing to do until we
            !    actually use (e.g., add another sparse vector)
          else
              ! Initialize full array for storage of source
              call create_cvector(grid, b%s, EDGE)
              b%allocated = .true.
          endif
       endif

       b%tx = iTx
       b%grid => grid

     end subroutine create_RHS

    !************************************************************
     subroutine deall_RHS(b)

       type (RHS_t), intent(inout)   :: b

       if (b%nonzero_BC) then
          call deall_cboundary(b%bc)

       endif

       if (b%nonzero_source) then
          if(b%sparse_source) then
             call deall_sparsevecc(b%sSparse)
          else
             call deall_cvector(b%s)
          endif
       endif

       nullify(b%grid)
       b%allocated = .false.

     end subroutine deall_RHS

     !************************************************************
     subroutine copy_RHS(bOut,bIn)

       !  3D  version
       implicit none
       type (RHS_t), intent(in)   :: bIn
       type (RHS_t), intent(inout)    :: bOut

       ! local variables
       integer              :: k

       if (.not. bIn%allocated) then
         call errStop('input EM RHS not allocated yet in copy_RHS')
       endif

       bOut%nonzero_Source = bIn%nonzero_Source
       bOut%sparse_Source = bIn%sparse_Source
       bOut%nonzero_BC = bIn%nonzero_BC
       call create_RHS(bIn%grid,bIn%tx,bOut)

       if (bIn%nonzero_BC) then
          call copy_cboundary(bOut%bc,bIn%bc)
       endif

       if (bIn%nonzero_Source) then
          if(bIn%sparse_Source) then
            call copy_sparsevecc(bOut%sSparse,bIn%sSparse)
          else
            call copy_cvector(bOut%s,bIn%s)
          endif
       endif

       bOut%adj = bIn%adj
       bOut%allocated = bIn%allocated

       !if (bIn%temporary) then
       !   call deall_RHS(bIn)
       !endif

     end subroutine copy_RHS

     !**********************************************************************
     subroutine zero_RHS(b)
     !  zeros a RHS object

       type(RHS_t), intent(inout)	:: b

       if(b%nonzero_source .and. b%allocated) then
          if(b%sparse_source) then
             !  if sparse vector is zeroed, all components are
             !    deleted ...
             call deall_sparsevecc(b%sSparse)
          else
             call zero_cvector(b%s)
          endif
       else if(b%nonzero_bc .and. b%allocated) then
          call zero_cboundary(b%bc)
       else
          if(.not.b%allocated) then
             call errStop('Input not yet allocated in zero_RHS')
          endif
       endif
     end subroutine zero_RHS


!**********************************************************************
!           rhsVector methods
!**********************************************************************

     subroutine create_rhsVector(grid,iTx,b)
     !  allocates and initializes arrays for the "rhs" structure
     !   set pointer to grid before calling
     !   3D version  ...
     !     does not create sparse vectors if sparsesource = .true.
     !       (this would in any event require knowing number of
     !         non-zero coefficients to allow for)

       type(grid_t), intent(in),target	:: grid
       integer, intent(in)              :: iTx
       type (rhsVector_t), intent(inout)   	:: b

       integer				:: k,istat

       if (b%allocated) then
          if (associated(b%grid, target=grid) .and. (b%tx == iTx)) then
             ! do nothing
             return
          else
             call deall_rhsVector(b)
          end if
       end if

       b%nPol = txDict(iTx)%nPol
       allocate(b%b(b%nPol), STAT=istat)
       allocate(b%Pol_name(b%nPol), STAT=istat)

       ! set up the mode names based on transmitter type;
       ! for now, only set up for MT. Used for I/O.
       ! FIX (2026-07-27): see the matching note in create_solnVector above --
       ! imode=1 is actually Ey-polarization, imode=2 is Ex-polarization, per
       ! boundary_ws.f90/boundary_wsS.f90's BC_x0_WS. Cosmetic-only label fix.
       if (trim(txDict(iTx)%tx_type) .eq. 'MT') then
        if (b%nPol == 2) then
            b%Pol_name(1) = 'Ey'
            b%Pol_name(2) = 'Ex'
        else
         call errStop('problem creating MT modes in create_rhsVector')
        end if
       end if

       do k = 1,b%nPol
          b%b(k)%nonzero_bc = b%nonzero_bc
          b%b(k)%nonzero_source = b%nonzero_source
          b%b(k)%sparse_source = b%sparse_source
          call create_RHS(grid,iTx,b%b(k))
       enddo

       b%tx = iTx
       b%grid => grid

       b%allocated = .true.

     end subroutine create_rhsVector

    !************************************************************
     subroutine deall_rhsVector(b)

       type (rhsVector_t), intent(inout)   :: b

       integer			:: k,istat

       if (associated(b%b)) then
          do k = 1,b%nPol
             call deall_RHS(b%b(k))
          enddo
          deallocate(b%Pol_name, STAT=istat)
          deallocate(b%b, STAT=istat)
       endif

       b%allocated = .false.

     end subroutine deall_rhsVector

     !************************************************************
     ! need copy_RHS for this... done by AK 2018-04-25
     subroutine copy_rhsVector(bOut,bIn)

       !  3D  version
       implicit none
       type (rhsVector_t), intent(in)	:: bIn
       type (rhsVector_t), intent(inout)	:: bOut

       ! local variables
       integer				:: k

       if (.not. bIn%allocated) then
         call errStop('input EM RHS not allocated yet in copy_rhsVector')
       endif

       bOut%nonzero_Source = bIn%nonzero_Source
       bOut%sparse_Source = bIn%sparse_Source
       bOut%nonzero_BC = bIn%nonzero_BC
       call create_rhsVector(bIn%grid,bIn%tx,bOut)

       do k = 1,bIn%nPol
          call copy_RHS(bOut%b(k),bIn%b(k))
       enddo

       bOut%allocated = bIn%allocated

       !if (bIn%temporary) then
       !   call deall_rhsVector(bIn)
       !endif

     end subroutine copy_rhsVector

     !**********************************************************************
     subroutine zero_rhsVector(b)
     !  zeros a rhsVector object

       type(rhsVector_t), intent(inout)	:: b

       integer			:: k

       do k = 1,b%nPol
          call zero_RHS(b%b(k))
       enddo
     end subroutine zero_rhsVector

     ! **********************************************************************
     ! * Creates a random perturbation in the EM RHS; AK 2018-04-25
     subroutine random_rhsVector(b,eps)

         implicit none
         type (rhsVector_t), intent(inout)                :: b
         real (kind=prec), intent(in), optional           :: eps
         ! local
         integer     :: k

         ! allow for multiple types of information if needed
         do k = 1,b%nPol
             if (.not. b%b(k)%allocated) then
                 call errStop('EM RHS not allocated in random_rhsVector')
             else

                 if (b%b(k)%nonzero_Source) then
                     if (b%b(k)%sparse_Source) then
                         ! sparse vector nonzero source
                         if (present(eps)) then
                             call random_sparsevecc(b%b(k)%sSparse,eps)
                         else
                             call random_sparsevecc(b%b(k)%sSparse,0.05*ONE)
                         end if
                     else
                         ! full vector nonzero source
                         if (present(eps)) then
                             call random_cvector(b%b(k)%s,eps)
                         else
                             call random_cvector(b%b(k)%s,0.05*ONE)
                         end if
                     end if
                 end if

                 ! nonzero boundary conditions
                 if (b%b(k)%nonzero_BC) then
                     if (present(eps)) then
                         call random_cboundary(b%b(k)%bc,eps)
                     else
                         call random_cboundary(b%b(k)%bc,0.05*ONE)
                     end if
                 end if
             end if
         enddo

     end subroutine random_rhsVector

     !**********************************************************************
     subroutine copy_solnVrhsV(b,e)
     !  implements b = e; copies to a full source vector

       type(rhsVector_t), intent(inout)     :: b
       type(solnVector_t), intent(in)       :: e

       integer          :: k

       if (.not. e%allocated) then
         call errStop('input EM soln not allocated yet in copy_solnVrhsV')
       endif

       b%nonzero_Source = .true.
       b%sparse_Source = .false.
       b%nonzero_BC = .false.
       call create_rhsVector(e%grid,e%tx,b)

       do k = 1,b%nPol
            b%b(k)%s = e%pol(k)
            b%b(k)%allocated = .true.
       enddo

     end subroutine copy_solnVrhsV

     !**********************************************************************
     subroutine getBC_solnVector(e,b)
     !  extracts the BC from e to save in b

       type(rhsVector_t), intent(inout)     :: b
       type(solnVector_t), intent(in)       :: e

       integer          :: k

       if (.not. e%allocated) then
         call errStop('input EM soln not allocated yet in getBC_solnVrhsV')
       endif

       b%nonzero_Source = .false.
       b%sparse_Source = .false.
       b%nonzero_BC = .true.
       call create_rhsVector(e%grid,e%tx,b)

       do k = 1,b%nPol
            call getBC(e%pol(k),b%b(k)%bc)
            b%b(k)%allocated = .true.
       enddo

     end subroutine getBC_solnVector

     !**********************************************************************

     subroutine sparse2full_rhsVector(b)

     !   Converts an rhsVector object from sparse to full representation,
     !   by consolidating sSparse and bc into a full cvector s

       type (rhsVector_t), intent(inout)             :: b

     !  local variables
       type(sparsevecc)         :: temp
       integer              :: k

       do k = 1,b%nPol
          if (.not. b%b(k)%s%allocated) then
            call create_cvector(b%b(k)%grid,b%b(k)%s,EDGE)
          end if
          if(b%b(k)%nonzero_Source .and. b%b(k)%sparse_Source) then
             ! add sparse vector to full
             call add_scvector(C_ONE,b%b(k)%sSparse,b%b(k)%s)
          end if
          if(b%b(k)%nonzero_BC) then
             ! convert BC to sparse vector and add to full
             call copy_bsparsevecc(b%b(k)%bc,temp)
             call add_scvector(C_ONE,temp,b%b(k)%s)
             call deall_sparsevecc(temp)
          end if
          b%b(k)%nonzero_Source = .true.
          b%b(k)%sparse_Source = .false.
          b%b(k)%nonzero_BC = .false.
       enddo

       b%nonzero_Source = .true.
       b%sparse_Source = .false.
       b%nonzero_BC = .false.


     end subroutine sparse2full_rhsVector

     !**********************************************************************

     subroutine add_sparseVrhsV(cs,SV,comb)

     !   Forms the linear combination cs*SV+comb where:
     !     cs is complex
     !     SV is an sparseVector object
     !     comb is an rhsVector object
     !   Result is returned in comb
     !
     !   In this implementation, an rhsVector object

       complex(kind=prec), intent(in)  :: cs
       type (sparseVector_t), intent(in)             :: SV  ! sparse vector
       type (rhsVector_t), intent(inout)             :: comb  ! full vector

     !  local variables
       type(sparsevecc)			:: temp
       integer				:: k

       comb%nonzero_source = .true.

       do k = 1,comb%nPol
          comb%b(k)%nonzero_source = comb%nonzero_source
          comb%b(k)%sparse_source = comb%sparse_source
          if(comb%b(k)%sparse_Source) then
             ! use sparse vector storage for output
             if(comb%b(k)%sSparse%allocated) then
                !  add to contentes of comb sparse vector and cs*SV
                call linComb_sparsevecc(comb%b(k)%sSparse,C_ONE, &
			SV%L(k),cs,temp)
             else
                call scMult_sparsevecc(cs,SV%L(k),temp)
             endif
             call copy_sparsevecc(temp,comb%b(k)%sSparse)
          else
             !  might want to check for allocation of comb%b(k)%s first
             call add_scvector(cs,SV%L(k),comb%b(k)%s)
          endif
       enddo

       call deall_sparsevecc(temp)

     end subroutine add_sparseVrhsV

!**********************************************************************
!           combined solnVector/rhsVector methods
!**********************************************************************
     function dotProd_rhsVsolnV(comb,FV,Conj_Case) result(c)
       ! computes a dot product between RHS vector and solution vector;
       ! does not compute anything from the boundary conditions!!!
       ! this might have to be changed.

       type (rhsVector_t), intent(in)             :: comb  ! rhs
       type (solnVector_t), intent(in)            :: FV  ! full vector
       logical, intent(in)                     :: conj_Case ! = .true.
       complex(kind=prec)       :: c

       !  local variables
       complex(kind=prec)   :: temp
       integer              :: k

       if((.not. comb%allocated) .or. (.not. FV%allocated)) then
            call errStop('RHS and solution vectors have to be allocated in dotProd_rhsVsolnV')
       elseif(comb%tx .ne. FV%tx) then
            call errStop('different transmitters on input to dotProd_rhsVsolnV')
       endif

       c = C_ZERO

       do k = 1,comb%nPol
          if(comb%b(k)%nonzero_source) then
             if(comb%b(k)%sparse_source) then
                if(Conj_Case) then
                temp = dotProd_scvector_f(comb%b(k)%sSparse,FV%pol(k))
                else
                temp = dotProd_noConj_scvector_f(comb%b(k)%sSparse,FV%pol(k))
                endif
             else
                if(Conj_Case) then
                temp = dotProd_cvector_f(comb%b(k)%s,FV%pol(k))
                else
                temp = dotProd_noConj_cvector_f(comb%b(k)%s,FV%pol(k))
                endif
             endif
          else
             temp = C_ZERO
          endif
          c = c + temp
       enddo

     end function dotProd_rhsVsolnV

!**********************************************************************
!           Basic rhsVectorMTX methods
!**********************************************************************

   subroutine create_rhsVectorMTX(nTx,bAll)

      integer, intent(in)               :: nTx
      type(rhsVectorMTX_t), intent(inout)  :: bAll

      !  local variables
      integer                           :: istat

      if (bAll%allocated) then
         if (bAll%nTx == nTx) then
            ! do nothing
            return
         else
            call deall_rhsVectorMTX(bAll)
         end if
      end if

      bAll%nTx = nTx
      allocate(bAll%combs(nTx), STAT=istat)
      bAll%allocated = .true.

   end subroutine create_rhsVectorMTX

   !**********************************************************************
   subroutine deall_rhsVectorMTX(bAll)

      type(rhsVectorMTX_t), intent(inout)     :: bAll

      !  local variables
      integer                           :: j, istat

      if (bAll%allocated) then
        do j = 1,bAll%nTx
          call deall_rhsVector(bAll%combs(j))
        end do
      end if

      if (associated(bAll%combs)) deallocate(bAll%combs, STAT=istat)
      bAll%nTx = 0
      bAll%allocated = .false.

   end subroutine deall_rhsVectorMTX

   !**********************************************************************
   subroutine random_rhsVectorMTX(bAll,eps)

    type(rhsVectorMTX_t), intent(inout)     :: bAll
    real (kind=prec), intent(in), optional  :: eps

    !  local variablesOh 
    integer                           :: j

    do j = 1,bAll%nTx
      if (present(eps)) then
        call random_rhsVector(bAll%combs(j),eps)
      else
        call random_rhsVector(bAll%combs(j),0.05*ONE)
      end if
    end do

   end subroutine random_rhsVectorMTX

   !**********************************************************************
   subroutine count_rhsVectorMTX(bAll,nTx_nPol)

      type(rhsVectorMTX_t), intent(in)    :: bAll
      integer, intent(inout)               :: nTx_nPol

      !  local variables
      integer                           :: j,istat

      if (.not. bAll%allocated) then
          call errStop('RHS not allocated in count_rhsVectorMTX')
      end if

      nTx_nPol = 0
      do j = 1,bAll%nTx
          nTx_nPol = nTx_nPol + bAll%combs(j)%nPol
      end do

   end subroutine count_rhsVectorMTX

end module SolnSpace
