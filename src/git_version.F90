! The git commit this executable was built from, from git describe:
!   673efa0         that commit
!   673efa0-dirty   that commit with uncommitted changes
!   unknown         built outside a git checkout
!
! The makefile passes the hash to this file only and compiles it again when the
! hash changes. It is not in a module, so that no other file has to be compiled
! again with it.
function git_version() result(version)

  implicit none

  character(len=64) :: version

  version = GITHASH

end function git_version
