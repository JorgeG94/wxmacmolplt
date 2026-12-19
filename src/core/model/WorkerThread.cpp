#include "WorkerThread.h"

thread_local WorkerThread * WorkerThread::current = nullptr;
