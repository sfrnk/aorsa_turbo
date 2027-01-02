! Results written to the file named by AORSA_DUMP, see dump_mod.f90.
      call dump('capr', capr(1:nnodex))
      call dump('yprime', yprime(1:nnodey))
      call dump('psi', psi(1:nnodex, 1:nnodey))
      call dump('xjx', xjx(1:nnodex, 1:nnodey))
      call dump('xjy', xjy(1:nnodex, 1:nnodey))
      call dump('xjz', xjz(1:nnodex, 1:nnodey))
      call dump('rho', rho(1:nnodex, 1:nnodey))
      call dump('bmod', bmod(1:nnodex, 1:nnodey))
      call dump('dldb_tot12', dldb_tot12(1:nnodex, 1:nnodey))
      call dump('xnea', xn_sp(1:nnodex, 1:nnodey, 0))
      call dump('xkte', xkt_sp(1:nnodex, 1:nnodey, 0))
      call dump('uxx', urot(1:nnodex, 1:nnodey,1,1))
      call dump('uxy', urot(1:nnodex, 1:nnodey,1,2))
      call dump('uxz', urot(1:nnodex, 1:nnodey,1,3))
      call dump('uyx', urot(1:nnodex, 1:nnodey,2,1))
      call dump('uyy', urot(1:nnodex, 1:nnodey,2,2))
      call dump('uyz', urot(1:nnodex, 1:nnodey,2,3))
      call dump('uzx', urot(1:nnodex, 1:nnodey,3,1))
      call dump('uzy', urot(1:nnodex, 1:nnodey,3,2))
      call dump('uzz', urot(1:nnodex, 1:nnodey,3,3))
      call dump('gradprlb', gradprlb(1:nnodex, 1:nnodey))
      call dump('dxxuyy', durot(1:nnodex, 1:nnodey,2,2,3))
      call dump('dyyuzz', durot(1:nnodex, 1:nnodey,3,3,4))
      if (nmax .gt. 0 .and. mmax .gt. 0) then
         call dump('zetai_table', zetai_table(1:nmax))
         call dump('dKdL_table', dKdL_table(1:mmax))
         call dump('z0_table1', z0_table1(1:nmax, 1:mmax))
         call dump('z1_table1', z1_table1(1:nmax, 1:mmax))
         call dump('z2_table1', z2_table1(1:nmax, 1:mmax))
      end if
      call dump('fdksav', fdksav(nkx1:nkx2, nky1:nky2))
      call dump('feksav', feksav(nkx1:nkx2, nky1:nky2))
      call dump('ffksav', ffksav(nkx1:nkx2, nky1:nky2))
      call dump('fgksav', fgksav(nkx1:nkx2, nky1:nky2))
      call dump('faksav', faksav(nkx1:nkx2, nky1:nky2))
      call dump('fpksav', fpksav(nkx1:nkx2, nky1:nky2))
      call dump('frksav', frksav(nkx1:nkx2, nky1:nky2))
      call dump('fqksav', fqksav(nkx1:nkx2, nky1:nky2))
      call dump('fsksav', fsksav(nkx1:nkx2, nky1:nky2))
      call dump('ealphak', ealphak(nkx1:nkx2, nky1:nky2))
      call dump('ebetak', ebetak(nkx1:nkx2, nky1:nky2))
      call dump('ebk', ebk(nkx1:nkx2, nky1:nky2))
      call dump('ealpha', ealpha(1:nnodex, 1:nnodey))
      call dump('ebeta', ebeta(1:nnodex, 1:nnodey))
      call dump('eb', eb(1:nnodex, 1:nnodey))
      call dump('eplus', eplus(1:nnodex, 1:nnodey))
      call dump('eminus', eminus(1:nnodex, 1:nnodey))
      call dump('bxwave', bxwave(1:nnodex, 1:nnodey))
      call dump('bywave', bywave(1:nnodex, 1:nnodey))
      call dump('bzwave', bzwave(1:nnodex, 1:nnodey))
      call dump('ntilda_e', ntilda_e(1:nnodex, 1:nnodey))
      do is = 0, 6
         do k = 1, 3
            call dump('xjp'//xyz(k:k)//sp_name(is),
     &         xjp_sp(1:nnodex, 1:nnodey, k, is))
         end do
      end do
      do is = 0, 6
         call dump('redotj'//sp_name(is),
     &      redotj_sp(1:nnodex, 1:nnodey, is))
      end do
      do is = 0, 6
         call dump('wdot'//trim(ion_name(is)),
     &      wdot_sp(1:nnodex, 1:nnodey, is))
      end do
      do is = 0, 6
         call dump('fx0'//trim(ion_name(is)),
     &      fx0_sp(1:nnodex, 1:nnodey, is))
         call dump('fy0'//trim(ion_name(is)),
     &      fy0_sp(1:nnodex, 1:nnodey, is))
         call dump('fz0'//trim(ion_name(is)),
     &      fz0_sp(1:nnodex, 1:nnodey, is))
      end do
      call dump('dldbavg', dldbavg(1:nnoderho))
      do is = 0, 3
         call dump('redotj'//sp_name(is)//'avg',
     &      redotjavg_sp(1:nnoderho, is))
      end do
      do is = 0, 3
         call dump('wdot'//trim(ion_name(is))//'avg',
     &      wdotavg_sp(1:nnoderho, is))
      end do
      do is = 0, 6
         call dump('wdot'//trim(ion_name(is))//'_ql',
     &      wdot_ql_sp(1:nnoderho, is))
      end do
      do is = 1, 6
         call dump('xn'//sp_name(is)//'a',
     &      xn_sp(1:nnodex, 1:nnodey, is))
      end do
      call dump('xna_slo', xn_sp(1:nnodex, 1:nnodey, 7))
      call dump('xkti', xkt_sp(1:nnodex, 1:nnodey, 1))
      do is = 2, 6
         call dump('xkt'//trim(ion_name(is)),
     &      xkt_sp(1:nnodex, 1:nnodey, is))
      end do
      call dump('zeff', zeff(1:nnodex, 1:nnodey))
      do is = 0, 6
         call dump('omgc'//trim(ion_name(is)),
     &      omgc_sp(1:nnodex, 1:nnodey, is))
      end do
      call dump('omgci_slo', omgc_sp(1:nnodex, 1:nnodey, 7))
      do is = 0, 6
         call dump('omgp'//sp_name(is)//'2',
     &      omgp2_sp(1:nnodex, 1:nnodey, is))
      end do
      call dump('omgp2_slo', omgp2_sp(1:nnodex, 1:nnodey, 7))
      call dump('pressi', pressi(1:nnodex, 1:nnodey))
      call dump('rhom1', rhom1(1:nnodex, 1:nnodey))
      call dump('omglh', omglh(1:nnodex, 1:nnodey))
      call dump('dxuxx', durot(1:nnodex, 1:nnodey,1,1,1))
      call dump('dyuxy', durot(1:nnodex, 1:nnodey,1,2,2))
      call dump('dxyuxz', durot(1:nnodex, 1:nnodey,1,3,5))
      call dump('dxxuyx', durot(1:nnodex, 1:nnodey,2,1,3))
      call dump('dyyuyz', durot(1:nnodex, 1:nnodey,2,3,4))
      call dump('dxuzx', durot(1:nnodex, 1:nnodey,3,1,1))
      call dump('dyuzy', durot(1:nnodex, 1:nnodey,3,2,2))
      call dump('dxyuzz', durot(1:nnodex, 1:nnodey,3,3,5))
      call dump('xj_slox', xjp_sp(1:nnodex, 1:nnodey, 1, 7))
      call dump('xj_sloy', xjp_sp(1:nnodex, 1:nnodey, 2, 7))
      call dump('xj_sloz', xjp_sp(1:nnodex, 1:nnodey, 3, 7))
      call dump('xjpx', xjpx(1:nnodex, 1:nnodey))
      call dump('xjpy', xjpy(1:nnodex, 1:nnodey))
      call dump('xjpz', xjpz(1:nnodex, 1:nnodey))
      call dump('xjpx_lab', xjpx_lab(1:nnodex, 1:nnodey))
      call dump('xjpy_lab', xjpy_lab(1:nnodex, 1:nnodey))
      call dump('xjpz_lab', xjpz_lab(1:nnodex, 1:nnodey))
      call dump('redotj', redotj(1:nnodex, 1:nnodey))
      call dump('redotjs', redotj_sp(1:nnodex, 1:nnodey, 7))
      call dump('redotjt', redotjt(1:nnodex, 1:nnodey))
      call dump('redotji', redotji(1:nnodex, 1:nnodey))
      call dump('redotj_ehst', redotj_ehst(1:nnodex, 1:nnodey))
      call dump('wdot', wdot(1:nnodex, 1:nnodey))
      do is = 0, 6
         call dump('fpol0'//trim(ion_name(is)),
     &      fpol0_sp(1:nnodex, 1:nnodey, is))
      end do
      do is = 0, 6
         call dump('fprl0'//trim(ion_name(is)),
     &      fprl0_sp(1:nnodex, 1:nnodey, is))
      end do
      do is = 0, 6
         call dump('fyp'//trim(ion_name(is)),
     &      fyp_sp(1:nnodex, 1:nnodey, is))
      end do
      call dump('fyp', fyp(1:nnodex, 1:nnodey))
      call dump('fx0', fx0(1:nnodex, 1:nnodey))
      call dump('fy0', fy0(1:nnodex, 1:nnodey))
      call dump('fz0', fz0(1:nnodex, 1:nnodey))
      do is = 4, 6
         call dump('redotj'//sp_name(is)//'avg',
     &      redotjavg_sp(1:nnoderho, is))
      end do
      do is = 4, 6
         call dump('wdot'//trim(ion_name(is))//'avg',
     &      wdotavg_sp(1:nnoderho, is))
      end do
      do is = 0, 6
         call dump('fz0'//trim(ion_name(is))//'avg',
     &      fz0avg_sp(1:nnoderho, is))
      end do
      call dump('vyavg', vyavg(1:nnoderho))
      do is = 1, 2
         call dump('xn'//sp_name(is)//'avg',
     &      xnavg_sp(1:nnoderho, is))
      end do
      call dump('xn6avg', xnavg_sp(1:nnoderho, 6))
      call dump('xktiavg', xktavg_sp(1:nnoderho, 1))
      call dump('xkti6avg', xktavg_sp(1:nnoderho, 6))
      call dump_close
