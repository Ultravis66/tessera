#include "threadBudget.H"

#ifdef USE_OMP
#include <omp.h>
#endif

namespace Foam
{
namespace threadBudget
{

static int requestedThreads = 0;

void record()
{
    # ifdef USE_OMP
    requestedThreads = omp_get_max_threads();
    # else
    requestedThreads = 1;
    # endif
}

int requested()
{
    if( requestedThreads > 0 )
        return requestedThreads;
    // not recorded (another executable): the current OpenMP default
    # ifdef USE_OMP
    return omp_get_max_threads();
    # else
    return 1;
    # endif
}

} // End namespace threadBudget
} // End namespace Foam
