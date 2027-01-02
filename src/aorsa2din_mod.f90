! Inputs of AORSA2D: the namelist groups aorsa2din and state of the file aorsa2d.in, with their
! defaults. doc/aorsa2d_namelist_descriptions.md says more about each of them.
!
! read_inputs reads the groups, checks the values, and stops the run with a list of all mistakes.
! Names that were removed are in removed and unused. python/update_input.py has the same names and
! converts old files; test/check_inputs.py compares the lists and the documentation.

module aorsa2din_mod
  use size_mod, only: nmodesmax, mmodesmax
  implicit none

  integer, parameter :: nphimx = 200, nphasemx = 12, maxant = 8
  integer, parameter, private :: not_set = -huge(1)

  ! --- grid and processes ---
  integer :: nmodesx = 128            ! Fourier modes, and grid points, in R
  integer :: nmodesy = 128            ! the same in Z
  integer :: nprow = 0, npcol = 0     ! processor grid. 0: the most square one for the number of processes
  real :: rwleft = 0.0                ! box: R of the left side (m). Sides that are 0 are put just outside of the
  real :: rwright = 0.0               ! R of the right side          last closed flux surface (not rwleft in a mirror)
  real :: ybottom = 0.0               ! Z of the lower side
  real :: ytop = 0.0                  ! Z of the upper side
  integer :: nboundary = 1            ! E = 0 outside of the flux surface psilim (1) or at the edge of the box (0)
  real :: psilim = .99                ! normalized flux of the boundary for nboundary = 1
  real :: rhomax = 1.0                ! end of the rho mesh of the flux surface averages

  ! --- equilibrium ---
  character(128) :: eqtype = 'tokamak'             ! 'tokamak' or 'mirror'
  character(128) :: eqdsk = 'g1080408021.txt'      ! g-file
  integer :: n_prof_flux = 0          ! rho = sqrt of the poloidal flux (0), or of the toroidal flux for rho < 1 (1)
  integer :: nsmooth = 4              ! times that the derivatives of B are smoothed
  real :: qavg0 = 1.0                 ! q of the collisional poloidal viscosity (flow)

  ! --- wave and antenna ---
  real :: freqcy = 3.2000E+07         ! frequency (Hz)
  integer :: nphi_array(nphimx) = not_set          ! toroidal mode numbers. Each is a run of its own
  real :: prfin = 0.0                 ! absorbed power to which the results are scaled (W). 0: not scaled
  integer :: norm = 1                 ! power that is prfin: E*.J (1), wdot (2), from the quasilinear coefficients (3)
  integer :: i_antenna = 1            ! current along Z: Gaussian (0), or cos(k0 antlc (Z - yant)) (1)
  integer :: nant = 1                 ! number of straps in the plane (yant, phaseant, ampant)
  real :: yant(maxant) = 0.0          ! Z of the middle of the strap (m)
  real :: phaseant(maxant) = 0.0      ! phase (radians)
  real :: ampant(maxant) = 1.0        ! amplitude
  real :: antlen = 1.0                ! length of the strap (m)
  real :: antlc = .0001               ! c / phase velocity of the current along the strap. 0: constant current
  real :: rant = 0.0                  ! R of the antenna (m). 0: at psiant
  logical :: curved_ant = .true.      ! the antenna follows a flux surface
  real :: psiant = 0.95               ! that flux surface, if rant = 0
  real :: dpsiant0 = .05              ! thickness of the current, in psi (curved_ant) or m. May be less than a cell
  real :: antang = 0.0                ! angle between the current and the poloidal direction (degrees)
  real :: curdnx = 1.0                ! current (A per m of toroidal length) along R
  real :: curdny = 1.0                ! along Z
  real :: curdnz = 1.0                ! along phi

  ! --- toroidal array of straps: weights in the sum over the modes ---
  integer :: nstrap = 4               ! number of straps
  real :: xlt = 20.0E-02              ! width of a strap (m)
  real :: wd = 50.0E-02               ! distance between the middles of two straps (m)
  real :: phase_array(nphasemx) = 0.0 ! phase of each strap (degrees)

  ! --- species: electrons, ion 1 (density from neutrality), ions 2 to 6 ---
  integer :: ndisti1 = 0              ! distribution of ion 1: Maxwellian (0), from netcdf_file1 (1)
  integer :: ndisti2 = 0              ! the same for ion 2 and netcdf_file2
  character(128) :: netcdf_file1 = 'phillips_nstx3.5.2.nc'      ! netCDF files of CQL3D
  character(128) :: netcdf_file2 = 'phillips_nstx3.5.2.nc'
  real :: enorm_factor = 0.0          ! velocity mesh to this times the energy of the mesh of CQL3D. 0: the same mesh
  real :: amu1 = 2.0000E+00           ! mass number
  real :: amu2 = 1.0000E+00
  real :: amu3 = 12.0
  real :: amu4 = 12.0
  real :: amu5 = 12.0
  real :: amu6 = 12.0
  real :: z1 = 1.0000E+00             ! charge number
  real :: z2 = 1.0000E+00
  real :: z3 = 6.0
  real :: z4 = 6.0
  real :: z5 = 6.0
  real :: z6 = 6.0

  ! --- profiles ---
  integer :: iprofile = 3             ! 1: Gaussian, 2: parabola in psi, 3: (1 - rho**beta)**alpha,
                                      ! 5: from the group state, with an edge layer, 6: from state only
  real :: xn0 = 3.1100E+19            ! electron density on the axis (m-3)
  real :: xn2 = 0.0                   ! density of the ions (iprofile = 3)
  real :: xn3 = 0.0
  real :: xn4 = 0.0
  real :: xn5 = 0.0
  real :: xn6 = 0.0
  real :: eta = 0.0                   ! density over that of the electrons: ion 2 (iprofile = 1, 2, 5, 6)
  real :: eta3 = 0.0                  ! ions 3 to 6 (iprofile = 1, 2)
  real :: eta4 = 0.0
  real :: eta5 = 0.0
  real :: eta6 = 0.0
  real :: xnlim = 0.0                 ! density at the edge (m-3)
  real :: xn2lim = 0.0
  real :: xn3lim = 0.0
  real :: xn4lim = 0.0
  real :: xn5lim = 0.0
  real :: xn6lim = 0.0
  real :: alphan = 1.0                ! exponents of the density
  real :: alphan2 = 1.0
  real :: alphan3 = 1.0
  real :: alphan4 = 1.0
  real :: alphan5 = 1.0
  real :: alphan6 = 1.0
  real :: betan = 2.0
  real :: betan2 = 2.0
  real :: betan3 = 2.0
  real :: betan4 = 2.0
  real :: betan5 = 2.0
  real :: betan6 = 2.0
  real :: te0 = 4.2900E+03            ! temperature on the axis (eV): electrons, ions 1 to 6
  real :: ti0 = 7.0700E+03
  real :: ti02 = 7.0700E+03
  real :: ti03 = 7.0700E+03
  real :: ti04 = 7.0700E+03
  real :: ti05 = 7.0700E+03
  real :: ti06 = 7.0700E+03
  real :: telim = 0.0000E+00          ! temperature at the edge (eV)
  real :: tilim = 0.0000E+00
  real :: ti2lim = 0.0000E+00
  real :: ti3lim = 0.0000E+00
  real :: ti4lim = 0.0000E+00
  real :: ti5lim = 0.0000E+00
  real :: ti6lim = 0.0000E+00
  real :: alphate = 1.0               ! exponents of the temperature
  real :: alphati = 1.0
  real :: alphati2 = 1.0
  real :: alphati3 = 1.0
  real :: alphati4 = 1.0
  real :: alphati5 = 1.0
  real :: alphati6 = 1.0
  real :: betate = 2.0
  real :: betati = 2.0
  real :: betati2 = 2.0
  real :: betati3 = 2.0
  real :: betati4 = 2.0
  real :: betati5 = 2.0
  real :: betati6 = 2.0
  real :: psipne = 0.50               ! width in psi for iprofile = 1
  real :: psimol = 1.00               ! not 1: a factor 1/(1 + (psi/psimol)**16) in the profiles (iprofile = 2, 3)
  real :: scrape = 100.               ! decay length in rho outside of psilim (iprofile = 3, 5)
  real :: nmin = 1.0e+18              ! electron density far outside (m-3)
  real :: Temin = .015                ! electron temperature far outside (keV, iprofile = 5)

  ! --- group state: profiles for iprofile = 5 and 6 ---
  integer, parameter :: nrho_max = 181
  integer :: S_nrho_n = 0                          ! number of points in rho
  real :: S_rho_n_grid(nrho_max) = 0.0             ! rho, increasing
  real :: S_n_s(nrho_max, 0:6) = 0.0               ! density (m-3) of the electrons and ions 1 to 6
  real :: S_T_s(nrho_max, 0:6) = 0.0               ! temperature (keV), on the same rho

  ! --- conductivity ---
  integer :: isigma = 1               ! hot (1) or cold plasma (0)
  integer :: lmax = 5                 ! largest harmonic of the ions
  integer :: lmaxe = 1                ! of the electrons
  integer :: nzfun = 1                ! 1: Z function broadened by the gradient of B. 0: not broadened.
                                      ! With symmetric_op > 0: gradients of B along the field line (1) or not (0)
  integer :: z2_electron = 0          ! 1: electrons with l = 0 from a table that includes d k_par / ds
  integer :: symmetric_op = 0         ! 0: conductivity at the observation point.
                                      ! 1: average with that at the point of the field. The reactive part absorbs no
                                      !    power, and the curl and artificial terms conserve it. No broadening.
                                      ! 2: as 1, with the Bessel functions of both modes for Maxwellian ions, so that
                                      !    E*.J and wdot agree for each ion. By iteration, 3 to 10 times as long.
                                      !    Use it where ions absorb at the second or a higher harmonic.
                                      ! See doc/symmetric_operator.md
  integer :: upshift = 1              ! 1: k_par of each mode. 0: n/R. -1: n/R for k_perp > xkperp_cutoff.
                                      ! -2: k_par not too close to 0
  integer :: nkperp = 201             ! points in k_perp of the tables for distributions of CQL3D
  real :: xnuome = 0.0                ! collision frequency / omega of the electrons (only with iprofile = 5 or 6)
  real :: xnuomi = 0.0                ! of the ions
  real :: delta0 = 0.0000E+00         ! artificial absorption of all modes (about 1e-4). 0 with symmetric_op > 0
  real :: damping = 0.0               ! artificial electron conductivity along B, for
  real :: xkperp_cutoff = 0.75        ! k_perp above this fraction of its largest value
  logical :: anti_alias = .false.     ! filter the solution: no modes above 2/3 of the largest n or m
  logical :: read_solution = .false.  ! do not solve, read the modes from solution.nc, the aorsa2d.nc of an earlier run

  ! --- absorbed power and quasilinear coefficients ---
  integer :: nzeta_wdote = 51         ! points in the argument of the Bessel functions, electrons. 1: no
                                      ! interpolation, 0: no wdot and no coefficients
  integer :: nzeta_wdoti = 51         ! the same for the ions
  logical :: use_new_wdot = .false.   ! .true.: wdot with the non-resonant terms (Maxwellian species only)
  integer :: nuper = 65               ! u_perp mesh of the coefficients
  integer :: nupar = 129              ! u_par mesh

  ! --- driven current and flow ---
  real :: zeffcd = 2.5000E+00         ! Zeff for the current drive efficiency
  integer :: ftrap = 1                ! effect of trapped particles on it: yes (1) or no (0)
  real :: taue = 50.0e-03             ! energy diffusion time of the flow calculation (s)

  ! --- dispersion relation ---
  real :: ydisp = 0.0                 ! Z (m) and
  real :: xkydisp = 0.0               ! k_Z (1/m) for which the determinant D(R, k_R) is calculated
  real :: xkx_ono = -30.              ! k_R and
  real :: xky_ono = 0.0               ! k_Z (1/m) for the electrostatic dispersion relation of Ono

  integer :: nphi_number              ! not an input: number of values in nphi_array

  namelist /aorsa2din/ &
       nmodesx, nmodesy, nprow, npcol, rwleft, rwright, ybottom, ytop, nboundary, psilim, rhomax, &
       eqtype, eqdsk, n_prof_flux, nsmooth, qavg0, &
       freqcy, nphi_array, prfin, norm, i_antenna, nant, yant, phaseant, ampant, antlen, antlc, rant, curved_ant, &
       psiant, dpsiant0, antang, curdnx, curdny, curdnz, &
       nstrap, xlt, wd, phase_array, &
       ndisti1, ndisti2, netcdf_file1, netcdf_file2, enorm_factor, &
       amu1, amu2, amu3, amu4, amu5, amu6, z1, z2, z3, z4, z5, z6, &
       iprofile, xn0, xn2, xn3, xn4, xn5, xn6, eta, eta3, eta4, eta5, eta6, &
       xnlim, xn2lim, xn3lim, xn4lim, xn5lim, xn6lim, &
       alphan, alphan2, alphan3, alphan4, alphan5, alphan6, betan, betan2, betan3, betan4, betan5, betan6, &
       te0, ti0, ti02, ti03, ti04, ti05, ti06, telim, tilim, ti2lim, ti3lim, ti4lim, ti5lim, ti6lim, &
       alphate, alphati, alphati2, alphati3, alphati4, alphati5, alphati6, &
       betate, betati, betati2, betati3, betati4, betati5, betati6, &
       psipne, psimol, scrape, nmin, Temin, &
       isigma, lmax, lmaxe, nzfun, z2_electron, symmetric_op, upshift, nkperp, xnuome, xnuomi, &
       delta0, damping, xkperp_cutoff, anti_alias, read_solution, &
       nzeta_wdote, nzeta_wdoti, use_new_wdot, nuper, nupar, &
       zeffcd, ftrap, taue, &
       ydisp, xkydisp, xkx_ono, xky_ono
  namelist /state/ S_nrho_n, S_rho_n_grid, S_n_s, S_T_s

  ! Removed inputs that have a replacement
  character(72), parameter, private :: removed(2, 19) = reshape([character(72) :: &
       'nphi_number', 'the number of values in nphi_array counts', &
       'signbz', 'the sign of B is taken from the g-file', &
       'igeom', 'the equilibrium is always a g-file', &
       'isolve', 'use read_solution = .true. for isolve = 0', &
       'ndiste', 'the electrons are always Maxwellian', &
       'use_no_damp', 'E*.J always has the artificial terms; the power balance shows them', &
       'root', 'all modes are always summed (root = ''none'')', &
       'write_for_azzam', 'the matrix is not written any more', &
       'odd_order', 'the terms of odd order are gone; symmetric_op has the gradients', &
       'eta_slo', 'there are no slowing-down ions any more', &
       'xnslo', 'there are no slowing-down ions any more', &
       'xnslolim', 'there are no slowing-down ions any more', &
       'nphi_sum_only', 'every run with several toroidal modes makes the sum', &
       'plot_only', 'the plots are made after the run: python/plot_aorsa.py', &
       'read_ztable', 'the table of the electron Z functions is always calculated', &
       'dfquotient', 'see python/plot_aorsa.py', &
       'rmin_zoom', 'use plot_aorsa.py --zoom R1,R2', &
       'rmax_zoom', 'use plot_aorsa.py --zoom R1,R2', &
       'yplot', 'use plot_aorsa.py --height Z'], [2, 19])
  ! and those that had no effect, or only one possible value
  character(*), parameter, private :: unused = ' ' // &
       'adip alim alphan_slo amu_slo aplasm b0 b1rat b2rat betan_slo dfreq dkz dthetant0 efold ekappa epszet ' // &
       'eqdsk_special eslowev flat grad i_write iabsorb ibackground ibessel idens iequat iexact iez inu iprint ' // &
       'iql iqprof iqx iroot itemp izfunc n_bin nabs ndisti3 ndisti4 ndisti5 ndisti6 nfreqm nkzm nmodeslb ' // &
       'nnode_local nnode_overlap nstep nwdot psipte psipti1 psipti2 psipti3 psipti4 psipti5 psipti6 q0 ' // &
       'ql_plot_interp rt rzoom1 rzoom2 theta_ant wdelt2 wdelta xbnch xdelt2 xdelta xleft xnu1ad xnu2ad xnu3ad ' // &
       'xnu4ad xnu5ad xnu6ad xnuabs xnudip xnuead xnwall xright xwall ymax yzoom1 yzoom2 z_slo ' // &
       's_ant_model_src s_distribution_fun s_m_impurity s_m_s s_nrho_t s_nspec s_nspec_th s_q_s s_ql_operator ' // &
       's_r0_mach s_r_axis s_r_max s_r_min s_rho_t_grid s_s_name s_t0 s_t1 s_z0_mach s_z_axis s_z_max s_z_min ' // &
       's_zeff '

  integer, private :: errors = 0      ! mistakes in the input

contains

  ! Reads and checks the inputs. All processes call it, lead is the one that prints
  subroutine read_inputs(unit, nproc, lead)
    integer, intent(in) :: unit, nproc
    logical, intent(in) :: lead
    character(256) :: msg
    integer :: ios

    rewind(unit)
    msg = ' '
    read(unit, aorsa2din, iostat=ios, iomsg=msg)
    if (ios /= 0) call not_read('aorsa2din')
    if (any(iprofile == [5, 6])) then
       rewind(unit)
       read(unit, state, iostat=ios, iomsg=msg)
       if (ios /= 0) call not_read('state')
       call need(S_nrho_n >= 2 .and. S_nrho_n <= nrho_max, 'S_nrho_n has to be 2 to 181')
       call stop_if_mistakes(lead)
       call need(all(S_n_s(:S_nrho_n, :) >= 0.0), 'there is a negative density in S_n_s')
    end if

    nphi_number = count(nphi_array /= not_set)
    if (any(nphi_array(1:nphi_number) == not_set)) call mistake('nphi_array has a gap', lead)
    if (nphi_number == 0) call mistake('nphi_array is not set', lead)

    if (nprow <= 0 .and. npcol <= 0) then                   ! the most square grid
       nprow = int(sqrt(real(nproc)) + 1.e-6)
       do while (mod(nproc, nprow) /= 0)
          nprow = nprow - 1
       end do
       npcol = nproc/nprow
    else if (nprow <= 0) then
       nprow = nproc/npcol
    else if (npcol <= 0) then
       npcol = nproc/nprow
    end if

    call need(nprow*npcol == nproc, 'nprow*npcol is not the number of processes')
    call need(nmodesx <= nmodesmax .and. nmodesy <= mmodesmax, &
         'nmodesx or nmodesy is larger than nmodesmax or mmodesmax in src/size_mod.f90')
    call need(nmodesx >= 4 .and. nmodesy >= 4, 'nmodesx and nmodesy have to be at least 4')
    call need((rwright > rwleft .or. rwright == 0.0) .and. (ytop > ybottom .or. ytop == 0.0 .or. ybottom == 0.0), &
         'the box needs rwleft < rwright and ybottom < ytop')
    call need(nboundary == 0 .or. nboundary == 1, 'nboundary has to be 0 or 1')
    call need(eqtype == 'tokamak' .or. eqtype == 'mirror', 'eqtype has to be ''tokamak'' or ''mirror''')
    call need(any(iprofile == [1, 2, 3, 5, 6]), 'iprofile has to be 1, 2, 3, 5 or 6')
    call need(i_antenna == 0 .or. i_antenna == 1, 'i_antenna has to be 0 or 1')
    call need(nant >= 1 .and. nant <= maxant, 'nant has to be 1 to 8')
    call need(nstrap >= 1 .and. nstrap <= nphasemx, 'nstrap has to be 1 to 12')
    call need(nphi_number == 1 .or. rant > 0.0, 'the sum over several toroidal modes needs rant > 0')
    call need(any(norm == [1, 2, 3]), 'norm has to be 1, 2 or 3')
    call need(all([ndisti1, ndisti2] == 0 .or. [ndisti1, ndisti2] == 1), 'ndisti1 and ndisti2 have to be 0 or 1')
    call need(enorm_factor >= 0.0, 'enorm_factor is negative')
    call need(isigma == 0 .or. isigma == 1, 'isigma has to be 0 or 1')
    call need(nzfun == 0 .or. nzfun == 1, 'nzfun has to be 0 or 1')
    call need(z2_electron == 0 .or. z2_electron == 1, 'z2_electron has to be 0 or 1')
    call need(any(upshift == [-2, -1, 0, 1]), 'upshift has to be -2 to 1')
    call need(all([ndisti1, ndisti2] == 0) .or. nkperp > 0 .and. mod(nupar, 2) == 1, &
         'a distribution of CQL3D needs nkperp > 0 and an odd nupar')
    call need(any(symmetric_op == [0, 1, 2]), 'symmetric_op has to be 0, 1 or 2')
    call need(symmetric_op == 0 .or. isigma == 1, 'symmetric_op > 0 needs isigma = 1')
    call need(symmetric_op == 0 .or. .not. use_new_wdot, 'symmetric_op > 0 needs use_new_wdot = .false.')
    call stop_if_mistakes(lead)

  contains

    subroutine not_read(group)
      character(*), intent(in) :: group
      character(200) :: line
      integer :: k
      line = ' '
      backspace(unit, iostat=k)                              ! where reading stopped
      if (k == 0) read(unit, '(a)', iostat=k) line
      call find_removed(unit, lead)
      if (errors == 0) call mistake('group '//group//', stopped at the line "'//trim(adjustl(line))// &
           '" or the one before it ('//trim(msg)//')', lead)
      call stop_if_mistakes(lead)
    end subroutine not_read

    subroutine need(ok, text)
      logical, intent(in) :: ok
      character(*), intent(in) :: text
      if (.not. ok) call mistake(text, lead)
    end subroutine need
  end subroutine read_inputs

  subroutine mistake(text, lead)
    character(*), intent(in) :: text
    logical, intent(in) :: lead
    errors = errors + 1
    if (lead) write(6, '(a)') 'aorsa2d.in: '//text
  end subroutine mistake

  subroutine stop_if_mistakes(lead)
    logical, intent(in) :: lead
    if (errors == 0) return
    if (lead) flush(6)
    error stop 'mistakes in aorsa2d.in'
  end subroutine stop_if_mistakes

  ! Looks through the file for names that were removed: the names before each =, outside of
  ! comments and strings
  subroutine find_removed(unit, lead)
    integer, intent(in) :: unit
    logical, intent(in) :: lead
    character(2000) :: line
    character(len(unused)) :: list
    character(64) :: name
    character(1) :: quote
    logical :: seen(size(removed, 2))
    integer :: i, k, ios

    rewind(unit)
    quote = ' '
    list = ' '
    seen = .false.
    do
       read(unit, '(a)', iostat=ios) line
       if (ios /= 0) exit
       do i = 1, len_trim(line)
          if (quote /= ' ') then
             if (line(i:i) == quote) quote = ' '
          else if (line(i:i) == '!') then
             exit
          else if (line(i:i) == '''' .or. line(i:i) == '"') then
             quote = line(i:i)
          else if (line(i:i) == '=') then
             name = name_before(line(:i-1))
             do k = 1, size(seen)
                if (removed(1, k) /= name .or. seen(k)) cycle
                seen(k) = .true.
                call mistake(trim(name)//' was removed: '//trim(removed(2, k)), lead)
             end do
             if (name /= ' ' .and. index(unused, ' '//trim(name)//' ') > 0 .and. &
                  index(' '//list, ' '//trim(name)//',') == 0) list = trim(list)//' '//trim(name)//','
          end if
       end do
    end do
    if (list /= ' ') call mistake('these had no effect, or only one possible value, and were removed:'// &
         list(:len_trim(list)-1), lead)
    if (errors > 0 .and. lead) write(6, '(a)') &
         'This file is for an older version. To convert it: python/update_input.py aorsa2d.in aorsa2d.in'
  end subroutine find_removed

  ! The name at the end of text, in lower case, without an index
  function name_before(text) result(name)
    character(*), intent(in) :: text
    character(64) :: name
    character(*), parameter :: letters = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_'
    integer :: i, j, k
    k = len_trim(text)
    if (k > 0) then
       if (text(k:k) == ')') k = len_trim(text(:index(text(:k), '(', back=.true.) - 1))
    end if
    j = verify(text(:k), letters, back=.true.)
    name = text(j+1:k)
    do i = 1, len_trim(name)
       if (name(i:i) >= 'A' .and. name(i:i) <= 'Z') name(i:i) = achar(iachar(name(i:i)) + 32)
    end do
  end function name_before

end module aorsa2din_mod
