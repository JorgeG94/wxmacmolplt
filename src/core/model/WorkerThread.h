/*
 * Small threading helpers for the grid calculations (replacing wxThread,
 * wxStopWatch and wxMilliSleep in the core).
 */

#ifndef MMP_WORKER_THREAD_H
#define MMP_WORKER_THREAD_H

#include <atomic>
#include <chrono>
#include <thread>

/**
 * A joinable worker thread: derive, implement Entry(), Run() it, then poll
 * IsAlive() and Wait() for it, or Delete() it to ask it to stop (the work
 * checks WorkerThread::This()->TestDestroy()) and wait for it.
 */
class WorkerThread {
public:
	WorkerThread(void) : alive(false), cancel(false) {}
	virtual ~WorkerThread(void) { if (thread.joinable()) thread.join(); }

	/// The work. Runs on the new thread.
	virtual void * Entry(void) = 0;

	void Run(void) {
		alive = true;
		thread = std::thread([this]() {
			current = this;
			Entry();
			alive = false;
		});
	}
	bool IsAlive(void) const { return alive; }
	/// Blocks until the thread has finished.
	void Wait(void) { if (thread.joinable()) thread.join(); }
	/// Asks the thread to stop and blocks until it has.
	void Delete(void) { cancel = true; Wait(); }
	/// True once Delete() asked the thread to stop.
	bool TestDestroy(void) const { return cancel; }

	/// The WorkerThread running the calling code (NULL on other threads).
	static WorkerThread * This(void) { return current; }
	/// Number of hardware threads (at least 1).
	static int GetCPUCount(void) {
		unsigned n = std::thread::hardware_concurrency();
		return n ? (int) n : 1;
	}

private:
	std::thread				thread;
	std::atomic<bool>		alive;
	std::atomic<bool>		cancel;
	static thread_local WorkerThread * current;
};

inline void MilliSleep(long ms) {
	std::this_thread::sleep_for(std::chrono::milliseconds(ms));
}

/// Milliseconds since construction.
class StopWatch {
public:
	StopWatch(void) : start(std::chrono::steady_clock::now()) {}
	long Time(void) const {
		return (long) std::chrono::duration_cast<std::chrono::milliseconds>(
			std::chrono::steady_clock::now() - start).count();
	}
private:
	std::chrono::steady_clock::time_point start;
};

#endif
