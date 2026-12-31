! Quasilinear coefficients as computed, for the file named by AORSA_DUMP, see dump_mod.f90.
! Later they are converted to cgs units with a velocity that depends on the number of ranks
! (for Maxwellian species: that of the last point on rank 0).
      call dump_open(myid)
      if (allocated(bqlavg_e)) then
         call dump('bqlavg_e', bqlavg_e)
         call dump('cqlavg_e', cqlavg_e)
         call dump('eqlavg_e', eqlavg_e)
         call dump('fqlavg_e', fqlavg_e)
      end if
      if (allocated(bqlavg_i1)) then
         call dump('bqlavg_i1', bqlavg_i1)
         call dump('cqlavg_i1', cqlavg_i1)
         call dump('eqlavg_i1', eqlavg_i1)
         call dump('fqlavg_i1', fqlavg_i1)
      end if
      if (allocated(bqlavg_i2)) then
         call dump('bqlavg_i2', bqlavg_i2)
         call dump('cqlavg_i2', cqlavg_i2)
         call dump('eqlavg_i2', eqlavg_i2)
         call dump('fqlavg_i2', fqlavg_i2)
      end if
      if (allocated(bqlavg_i3)) then
         call dump('bqlavg_i3', bqlavg_i3)
         call dump('cqlavg_i3', cqlavg_i3)
         call dump('eqlavg_i3', eqlavg_i3)
         call dump('fqlavg_i3', fqlavg_i3)
      end if
      if (allocated(bqlavg_i4)) then
         call dump('bqlavg_i4', bqlavg_i4)
         call dump('cqlavg_i4', cqlavg_i4)
         call dump('eqlavg_i4', eqlavg_i4)
         call dump('fqlavg_i4', fqlavg_i4)
      end if
      if (allocated(bqlavg_i5)) then
         call dump('bqlavg_i5', bqlavg_i5)
         call dump('cqlavg_i5', cqlavg_i5)
         call dump('eqlavg_i5', eqlavg_i5)
         call dump('fqlavg_i5', fqlavg_i5)
      end if
      if (allocated(bqlavg_i6)) then
         call dump('bqlavg_i6', bqlavg_i6)
         call dump('cqlavg_i6', cqlavg_i6)
         call dump('eqlavg_i6', eqlavg_i6)
         call dump('fqlavg_i6', fqlavg_i6)
      end if
