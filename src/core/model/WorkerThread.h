/*
 * Small threading helpers for the grid calculations (replacing wxThread,
 * wxStopWatch and wxMilliSleep in the core).
 */

#ifndef MMP_WORKER_THREAD_H
#define MMP_WORKER_THREAD_H

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <memory>
#include <thread>
#include <vector>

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

	/// Starts the thread. Throws what std::thread throws when the system cannot create one;
	/// the object is then not alive and has nothing to join.
	void Run(void) {
		alive = true;
		try {
			thread = std::thread([this]() {
				current = this;
				Entry();
				alive = false;
			});
		} catch (...) {
			alive = false;
			throw;
		}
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
	/// Number of hardware threads (at least 1), or the MMP_THREADS
	/// environment variable if it is set.
	static int GetCPUCount(void) {
		static const int count = [] {
			const char * env = getenv("MMP_THREADS");
			if (env && atoi(env) > 0) return atoi(env);
			unsigned n = std::thread::hardware_concurrency();
			return n ? (int) n : 1;
		}();
		return count;
	}
	/// Threads to use for work items: one per CPU, but no more than
	/// items, so that every thread gets at least one.
	static int ThreadsFor(long items) {
		long n = GetCPUCount();
		if (n > items) n = items;
		return n < 1 ? 1 : (int) n;
	}
	/// End (exclusive) of thread i's share when items are split evenly
	/// between count threads; thread i starts where thread i-1 ends.
	static long SliceEnd(long items, int i, int count) {
		return (items * (i + 1)) / count;
	}

private:
	std::thread				thread;
	std::atomic<bool>		alive;
	std::atomic<bool>		cancel;
	static thread_local WorkerThread * current;
};

/**
 * Owns the threads of one parallel task. Declare it after the data the threads read, so that every
 * way out of the scope (a normal return, an exception while starting the next thread, an exception
 * from the progress callback) first asks the threads still running to stop and waits for them, and
 * only then destroys that data and the threads themselves. Slot i holds the i-th thread started
 * until Finish(i) or Cancel(i) frees it.
 */
class WorkerThreadGroup {
public:
	WorkerThreadGroup(void) = default;
	WorkerThreadGroup(const WorkerThreadGroup &) = delete;
	WorkerThreadGroup & operator=(const WorkerThreadGroup &) = delete;
	~WorkerThreadGroup(void) { CancelAll(); }

	/// Takes ownership of thread and starts it. It stays owned, and is cleaned up with the group,
	/// if Run() throws.
	void Start(std::unique_ptr<WorkerThread> thread) {
		threads.push_back(std::move(thread));
		threads.back()->Run();
	}
	size_t Size(void) const { return threads.size(); }
	/// The thread in slot i, or NULL once it has been finished or cancelled.
	WorkerThread * Get(size_t i) const { return threads[i].get(); }
	/// Waits for the thread in slot i, which is then freed. Does nothing for a freed slot.
	void Finish(size_t i) {
		if (!threads[i]) return;
		threads[i]->Wait();
		threads[i].reset();
	}
	/// Asks the thread in slot i to stop and waits for it (Delete()), then frees it.
	void Cancel(size_t i) {
		if (!threads[i]) return;
		threads[i]->Delete();
		threads[i].reset();
	}
	void CancelAll(void) {
		for (size_t i = 0; i < threads.size(); i++) Cancel(i);
	}

private:
	std::vector<std::unique_ptr<WorkerThread> > threads;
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
