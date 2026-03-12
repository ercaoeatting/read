//#include <unistd.h>
//#include <sys/resource.h>
#include <time.h>

double TimeUsed(void ){
  /*
  struct rusage usage;
  double sys_time, usr_time;
  if (getrusage(RUSAGE_SELF, &usage) == 0) {
    usr_time = (double)(usage.ru_utime.tv_sec) +
               (double)(usage.ru_utime.tv_usec)*0.000001;//1000000.0;
    sys_time = (double)(usage.ru_stime.tv_sec) +
               (double)(usage.ru_stime.tv_usec)*0.000001;//1000000.0;
   return(usr_time+sys_time);
  }
  else
    return(-1.0);
    */
  return (clock()/CLOCKS_PER_SEC);
}
