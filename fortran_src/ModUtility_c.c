//  Copyright (C) 2002 Regents of the University of Michigan,
// portions used with permission
// For more information, see http://csem.engin.umich.edu/tools/swmf

#include <sys/stat.h>
#include <errno.h>
#include <stdio.h>

/** 

@brief Create a directory with permission "perm".

@param path Path to new directory

@return 0 for success, -1 for failure

*/
int make_dir_c(const char *path, int perm, int *mkdir_errno)
{

  // printf("perm= %o\n", perm);
  // Make the directory
  // NOTE (STET-claude build): MinGW/Windows mkdir() takes only a path, no
  // permission bits -- patched here since mkdir(path,perm) doesn't exist on
  // this platform. See BUILD_NOTES.md.
#if defined(_WIN32) || defined(__MINGW32__) || defined(__MINGW64__)
  int retval = mkdir(path);
#else
  int retval = mkdir(path, perm);
#endif

  *mkdir_errno = errno;

  // It is not an error if the directory already exists
  if(errno == EEXIST){
    retval = 0;
  }

  return retval;

}
