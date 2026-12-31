! Quasilinear coefficients as computed, for the file named by AORSA_DUMP, see dump_mod.f90.
! Later they are converted to cgs units with a velocity that depends on the number of ranks
! (for Maxwellian species: that of the last point on rank 0).
      call dump_open(myid)
      if (allocated(ql(0)%c)) then
         call dump('bqlavg_e', ql(0)%c(:,:,:,1))
         call dump('cqlavg_e', ql(0)%c(:,:,:,2))
         call dump('eqlavg_e', ql(0)%c(:,:,:,3))
         call dump('fqlavg_e', ql(0)%c(:,:,:,4))
      end if
      if (allocated(ql(1)%c)) then
         call dump('bqlavg_i1', ql(1)%c(:,:,:,1))
         call dump('cqlavg_i1', ql(1)%c(:,:,:,2))
         call dump('eqlavg_i1', ql(1)%c(:,:,:,3))
         call dump('fqlavg_i1', ql(1)%c(:,:,:,4))
      end if
      if (allocated(ql(2)%c)) then
         call dump('bqlavg_i2', ql(2)%c(:,:,:,1))
         call dump('cqlavg_i2', ql(2)%c(:,:,:,2))
         call dump('eqlavg_i2', ql(2)%c(:,:,:,3))
         call dump('fqlavg_i2', ql(2)%c(:,:,:,4))
      end if
      if (allocated(ql(3)%c)) then
         call dump('bqlavg_i3', ql(3)%c(:,:,:,1))
         call dump('cqlavg_i3', ql(3)%c(:,:,:,2))
         call dump('eqlavg_i3', ql(3)%c(:,:,:,3))
         call dump('fqlavg_i3', ql(3)%c(:,:,:,4))
      end if
      if (allocated(ql(4)%c)) then
         call dump('bqlavg_i4', ql(4)%c(:,:,:,1))
         call dump('cqlavg_i4', ql(4)%c(:,:,:,2))
         call dump('eqlavg_i4', ql(4)%c(:,:,:,3))
         call dump('fqlavg_i4', ql(4)%c(:,:,:,4))
      end if
      if (allocated(ql(5)%c)) then
         call dump('bqlavg_i5', ql(5)%c(:,:,:,1))
         call dump('cqlavg_i5', ql(5)%c(:,:,:,2))
         call dump('eqlavg_i5', ql(5)%c(:,:,:,3))
         call dump('fqlavg_i5', ql(5)%c(:,:,:,4))
      end if
      if (allocated(ql(6)%c)) then
         call dump('bqlavg_i6', ql(6)%c(:,:,:,1))
         call dump('cqlavg_i6', ql(6)%c(:,:,:,2))
         call dump('eqlavg_i6', ql(6)%c(:,:,:,3))
         call dump('fqlavg_i6', ql(6)%c(:,:,:,4))
      end if
