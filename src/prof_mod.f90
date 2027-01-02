! Nested wall-clock timers, after tt_mod_tprof in TORIC.
!
!   call profstart('name') ... call profend('name')    nested timers
!   call profend('name', .true.)                       also print the time (rank 0)
!   call profcount('name', x)                          counters (operations, points)
!   call profstat                                      report, called by all ranks
!
! The self time of a timer is its total time without the timers started inside
! it. Self times add up to the time of the outermost timer, whose own self time
! is what no other timer covers ("untimed").
!
! profstat prints the timers sorted by self time with the minimum, mean and
! maximum over the ranks, and writes them to aorsa2d.nc: timer_name, timer_calls,
! timer_self and timer_total (min, mean, max), counter_name, and counter_value
! (sum, maximum per rank).
!
! Not thread safe: call it outside of OpenMP parallel regions.

module prof_mod

  use mpi
  use nc_out, only: put
  use, intrinsic :: iso_fortran_env, only: r8 => real64, i8 => int64

  implicit none
  private
  public :: profstart, profend, profcount, profstat, proftime, r8

  integer, parameter :: maxtimer = 256, maxlevel = 64, namelen = 40

  type timer_t
     character(len=namelen) :: name = ' '
     integer(i8) :: calls = 0
     real(r8) :: total = 0, self = 0
  end type timer_t

  type(timer_t), save :: timers(maxtimer)
  integer, save :: ntimer = 0, nlevel = 0, ncounter = 0
  integer, save :: stack(maxlevel)
  real(r8), save :: started(maxlevel), inside(maxlevel)
  character(len=namelen), save :: cname(maxtimer)
  real(r8), save :: cvalue(maxtimer)

contains

  function proftime() result(t)
    ! Wall-clock time in seconds. Also works before mpi_init.
    real(r8) :: t
    integer(i8) :: n, rate
    call system_clock(n, rate)
    t = real(n, r8) / real(rate, r8)
  end function proftime

  function find(name) result(i)
    ! Index of a timer; a new name is added.
    character(len=*), intent(in) :: name
    integer :: i
    do i = 1, ntimer
       if (timers(i)%name == name) return
    end do
    if (ntimer == maxtimer) error stop 'prof_mod: too many timers'
    ntimer = ntimer + 1
    timers(ntimer)%name = name
  end function find

  subroutine profstart(name)
    character(len=*), intent(in) :: name
    if (nlevel == maxlevel) error stop 'prof_mod: timers nested too deeply'
    nlevel = nlevel + 1
    stack(nlevel) = find(name)
    inside(nlevel) = 0
    started(nlevel) = proftime()
  end subroutine profstart

  subroutine profend(name, print_time)
    character(len=*), intent(in) :: name
    logical, intent(in), optional :: print_time
    real(r8) :: dt
    integer :: i, rank, ierr
    logical :: is_open

    dt = proftime()
    if (nlevel == 0) error stop 'prof_mod: profend without profstart'
    i = stack(nlevel)
    if (timers(i)%name /= name) then
       write(*,*) 'prof_mod: profend(', name, ') but the last started is ', timers(i)%name
       error stop 'prof_mod: timers not nested'
    end if
    dt = dt - started(nlevel)
    timers(i)%calls = timers(i)%calls + 1
    timers(i)%total = timers(i)%total + dt
    timers(i)%self = timers(i)%self + dt - inside(nlevel)
    nlevel = nlevel - 1
    if (nlevel > 0) inside(nlevel) = inside(nlevel) + dt

    if (.not. present(print_time)) return
    if (.not. print_time) return
    call mpi_comm_rank(mpi_comm_world, rank, ierr)
    if (rank /= 0) return
    write(6, 100) name, dt
    inquire(unit=15, opened=is_open)
    if (is_open) write(15, 100) name, dt
100 format('time for ', a, ' = ', f0.4, ' s')
  end subroutine profend

  subroutine profcount(name, x)
    ! Adds x to a counter. Meant for the total of a loop, not for its inner part.
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: x
    integer :: i
    do i = 1, ncounter
       if (cname(i) == name) then
          cvalue(i) = cvalue(i) + x
          return
       end if
    end do
    if (ncounter == maxtimer) error stop 'prof_mod: too many counters'
    ncounter = ncounter + 1
    cname(ncounter) = name
    cvalue(ncounter) = x
  end subroutine profcount

  function peak_memory() result(gb)
    ! Largest resident size of this process so far, 0 if not known.
    real(r8) :: gb, kb
    character(len=128) :: line
    integer :: lun, io
    gb = 0
    open(newunit=lun, file='/proc/self/status', status='old', action='read', iostat=io)
    if (io /= 0) return
    do
       read(lun, '(a)', iostat=io) line
       if (io /= 0) exit
       if (line(1:6) == 'VmHWM:') then
          read(line(7:index(line, 'kB')-1), *) kb
          gb = kb / 1048576
          exit
       end if
    end do
    close(lun)
  end function peak_memory

  subroutine profstat
    ! Every timer still running is included up to now, except in its number of calls.
    integer, parameter :: tag = 7301
    integer :: rank, nproc, ierr, irank, i, j, nknown, n(2), status(mpi_status_size)
    real(r8) :: now, dt, child
    real(r8) :: t(6, maxtimer), c(2, maxtimer), rtime(2, maxtimer), rcvalue(maxtimer)
    integer :: nseen(maxtimer), order(maxtimer)
    character(len=namelen) :: rname(maxtimer), rcname(maxtimer), label
    integer(i8) :: calls(maxtimer), rcalls(maxtimer)

    call profcount('peak memory (GB)', peak_memory())
    call mpi_comm_rank(mpi_comm_world, rank, ierr)
    call mpi_comm_size(mpi_comm_world, nproc, ierr)

    now = proftime()
    child = 0
    do i = nlevel, 1, -1
       j = stack(i)
       dt = now - started(i)
       timers(j)%total = timers(j)%total + dt
       timers(j)%self = timers(j)%self + dt - inside(i) - child
       child = dt
    end do
    nlevel = 0

    do i = 1, ntimer
       rname(i) = timers(i)%name
       rcalls(i) = timers(i)%calls
       rtime(:, i) = [timers(i)%self, timers(i)%total]
    end do

    if (rank /= 0) then
       n = [ntimer, ncounter]
       call mpi_send(n, 2, mpi_integer, 0, tag, mpi_comm_world, ierr)
       call mpi_send(rname, ntimer*namelen, mpi_character, 0, tag, mpi_comm_world, ierr)
       call mpi_send(rcalls, ntimer, mpi_integer8, 0, tag, mpi_comm_world, ierr)
       call mpi_send(rtime, 2*ntimer, mpi_real8, 0, tag, mpi_comm_world, ierr)
       call mpi_send(cname, ncounter*namelen, mpi_character, 0, tag, mpi_comm_world, ierr)
       call mpi_send(cvalue, ncounter, mpi_real8, 0, tag, mpi_comm_world, ierr)
       return
    end if

    nseen = 1
    calls = rcalls
    do i = 1, ntimer
       t(1:3, i) = rtime(1, i)
       t(4:6, i) = rtime(2, i)
    end do
    do i = 1, ncounter
       c(:, i) = cvalue(i)
    end do

    ! The ranks need not have the same timers: match them by name.
    do irank = 1, nproc - 1
       call mpi_recv(n, 2, mpi_integer, irank, tag, mpi_comm_world, status, ierr)
       call mpi_recv(rname, n(1)*namelen, mpi_character, irank, tag, mpi_comm_world, status, ierr)
       call mpi_recv(rcalls, n(1), mpi_integer8, irank, tag, mpi_comm_world, status, ierr)
       call mpi_recv(rtime, 2*n(1), mpi_real8, irank, tag, mpi_comm_world, status, ierr)
       call mpi_recv(rcname, n(2)*namelen, mpi_character, irank, tag, mpi_comm_world, status, ierr)
       call mpi_recv(rcvalue, n(2), mpi_real8, irank, tag, mpi_comm_world, status, ierr)
       do j = 1, n(1)
          nknown = ntimer
          i = find(rname(j))
          if (i > nknown) then
             t(:, i) = 0; calls(i) = 0; nseen(i) = 0
          end if
          nseen(i) = nseen(i) + 1
          calls(i) = max(calls(i), rcalls(j))
          t(1:4:3, i) = min(t(1:4:3, i), rtime(:, j))
          t(2:5:3, i) = t(2:5:3, i) + rtime(:, j)
          t(3:6:3, i) = max(t(3:6:3, i), rtime(:, j))
       end do
       do j = 1, n(2)
          do i = 1, ncounter
             if (cname(i) == rcname(j)) exit
          end do
          if (i > ncounter) then
             ncounter = i
             cname(i) = rcname(j)
             c(:, i) = 0
          end if
          c(1, i) = c(1, i) + rcvalue(j)
          c(2, i) = max(c(2, i), rcvalue(j))
       end do
    end do
    do i = 1, ntimer
       t(2:5:3, i) = t(2:5:3, i) / nproc
       if (nseen(i) < nproc) t(1:4:3, i) = 0      ! some rank does not have it
    end do

    order(1:ntimer) = [(i, i = 1, ntimer)]         ! sort by mean self time
    do i = 2, ntimer
       j = order(i)
       do irank = i - 1, 1, -1
          if (t(2, order(irank)) >= t(2, j)) exit
          order(irank+1) = order(irank)
       end do
       order(irank+1) = j
    end do

    write(6, '(/,a,i0,a)') ' Time profile in seconds, ', nproc, ' rank(s)'
    write(6, '(1x,a40,a9,3a10,a11,2a10)') 'timer', 'calls', 'self min', 'mean', 'max', &
         'total min', 'mean', 'max'
    do j = 1, ntimer
       i = order(j)
       label = timers(i)%name
       if (i == 1) label = trim(label) // ' (untimed)'
       write(6, '(1x,a40,i9,3f10.4,f11.4,2f10.4)') label, calls(i), t(:, i)
    end do
    do i = 1, ncounter
       write(6, '(1x,a40,a,es12.4,a,es12.4)') cname(i), ' sum', c(1, i), '   max per rank', c(2, i)
    end do

    call put('timer_name', timers(order(:ntimer))%name, 'name,timer', 'parts of the code', ' ')
    call put('timer_calls', int(calls(order(:ntimer))), 'timer', 'number of calls', ' ')
    call put('timer_self', t(1:3, order(:ntimer)), 'min_mean_max,timer', &
         'time without the timers inside, over the ranks', 's')
    call put('timer_total', t(4:6, order(:ntimer)), 'min_mean_max,timer', 'time, over the ranks', 's')
    call put('counter_name', cname(:ncounter), 'name,counter', 'counters', ' ')
    call put('counter_value', c(:, :ncounter), 'sum_max,counter', 'sum and maximum over the ranks', ' ')
  end subroutine profstat

end module prof_mod
