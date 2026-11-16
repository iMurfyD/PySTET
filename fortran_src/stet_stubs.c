/* STET-claude build stubs.
 *
 * See BUILD_NOTES.md "Issue #2" for why these exist. Two unresolved link
 * symbols that are not provided by this toolchain:
 *
 * 1. acc_set_error_routine -- an NVIDIA HPC SDK / PGI OpenACC extension
 *    (not part of the OpenACC standard GNU's libgomp implements). Called
 *    from ModUtility.f90's set_acc_error_handler() to register a GPU error
 *    callback. Irrelevant for this CPU-only single-process build, so it's
 *    stubbed as a no-op.
 *
 * 2. MPI_IN_PLACE -- ModMpiOrig.f90 does `include 'mpif.h'` *inside* a
 *    Fortran module, which makes gfortran mangle the DLLIMPORT'd
 *    MPI_IN_PLACE variable from MS-MPI's mpif.h as a module-qualified
 *    symbol (__imp___modmpiorig_MOD_mpi_in_place) that the real msmpi.dll
 *    import library does not export under that name. We provide our own
 *    backing symbol here so the link succeeds; its value is never
 *    dereferenced at runtime (MPI_IN_PLACE is only ever compared by
 *    address as a sentinel), and this program does not use MPI's
 *    "in place" collective variants.
 */

void acc_set_error_routine(void *FuncPtr)
{
  (void)FuncPtr;
}

static long long mpi_in_place_sentinel = -1;
void *__imp___modmpiorig_MOD_mpi_in_place = &mpi_in_place_sentinel;
