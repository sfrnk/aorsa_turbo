! Quasilinear coefficients as computed, for the file named by AORSA_DUMP, see dump_mod.f90.
! Later they are converted to cgs units with a velocity that depends on the number of ranks
! (for Maxwellian species: that of the last point on rank 0).
      call dump_open(myid)
      do is = 0, 6
         if (.not. allocated(ql(is)%c)) cycle
         call dump('bqlavg_'//trim(ion_name(is)), ql(is)%c(:,:,:,1))
         call dump('cqlavg_'//trim(ion_name(is)), ql(is)%c(:,:,:,2))
         call dump('eqlavg_'//trim(ion_name(is)), ql(is)%c(:,:,:,3))
         call dump('fqlavg_'//trim(ion_name(is)), ql(is)%c(:,:,:,4))
      end do
