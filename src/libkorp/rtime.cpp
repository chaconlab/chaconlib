#include "rtime.h"

#ifdef _WIN32
// Windows version of the timer
void timer::startTimer()
{
    QueryPerformanceCounter(&start);
}

void timer::stopTimer()
{
    QueryPerformanceCounter(&stop);
}

double timer::getElapsedTime()
{
	LARGE_INTEGER time;
	time.QuadPart = stop.QuadPart - start.QuadPart;
    return ((double)time.QuadPart /(double)frequency.QuadPart);
}

timer::timer(void)
{
	QueryPerformanceFrequency(&frequency);
}

#else
// Linux version of the timer
void timerReal::startTimer()
{
    clock_gettime(CLOCK_REALTIME,&start);
}

void timerReal::stopTimer()
{
    clock_gettime(CLOCK_REALTIME,&stop);
}

double timerReal::getElapsedTime()
{
	double elapsed;
	elapsed = (double)(stop.tv_sec - start.tv_sec) + (double)(stop.tv_nsec - start.tv_nsec) / 1000000000.0;
	return elapsed;
}
#endif
