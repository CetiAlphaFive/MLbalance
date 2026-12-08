// Minimal per-call worker threads (SPEC sections 9a/9b).  Threads are created and
// joined inside each call; no persistent pool.  Workers must not call the R API.
#ifndef FRF_PARALLEL_H
#define FRF_PARALLEL_H

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace frf {

// Polled by the calling (main) thread while workers run; returns true on a user
// interrupt.  Supplied by the R glue layer; nullptr = never interrupted.
using PollFn = bool (*)();

// Runs body(worker_index) on n_workers threads.  Every exception escaping body is
// caught into a per-worker slot and sets `stop`.  The calling thread waits, polling
// `poll` every ~50 ms; on an interrupt it sets `stop` and keeps waiting.  After all
// workers are joined, the first stored exception (lowest worker index) is rethrown.
// Returns true iff the run was interrupted.
template <class Body>
bool run_workers(int n_workers, std::atomic<bool>& stop, Body&& body, PollFn poll) {
  n_workers = std::max(n_workers, 1);
  std::vector<std::exception_ptr> errors(static_cast<size_t>(n_workers));
  std::exception_ptr spawn_error;
  std::mutex mu;
  std::condition_variable cv;
  int done = 0;
  std::vector<std::thread> threads;
  threads.reserve(static_cast<size_t>(n_workers));
  for (int w = 0; w < n_workers; ++w) {
    try {
      threads.emplace_back([&, w] {
        try {
          body(w);
        } catch (...) {
          errors[static_cast<size_t>(w)] = std::current_exception();
          stop.store(true);
        }
        {
          std::lock_guard<std::mutex> lk(mu);
          ++done;
        }
        cv.notify_one();
      });
    } catch (...) {  // could not create a thread: stop the others, report after join
      spawn_error = std::current_exception();
      stop.store(true);
      break;
    }
  }
  bool interrupted = false;
  {
    std::unique_lock<std::mutex> lk(mu);
    const int started = static_cast<int>(threads.size());
    while (done < started) {
      cv.wait_for(lk, std::chrono::milliseconds(50));
      if (done < started && !interrupted && poll != nullptr) {
        lk.unlock();
        if (poll()) {
          interrupted = true;
          stop.store(true);
        }
        lk.lock();
      }
    }
  }
  for (std::thread& t : threads) t.join();
  for (std::exception_ptr& e : errors)
    if (e) std::rethrow_exception(e);
  if (spawn_error) std::rethrow_exception(spawn_error);
  return interrupted;
}

// Worker planning from a rough work estimate, in nanoseconds of one core.  A round
// whose whole estimate is below kWorkPerWorker, or that would get one worker and is
// below kInlineMaxNs, runs inline on the calling thread (no thread is created; nothing
// to interrupt in that time); otherwise it gets one worker per
// kWorkPerWorker of work, at most n_threads and n_items, and at least one, so the
// calling thread keeps polling for interrupts.  Outputs never depend on the worker
// count.  TUNED on arm64 (X925), where creating + joining a thread costs ~20-40 us and a
// fit runs four rounds; the per-call-site estimates are order-of-magnitude.  Re-check
// on x86.
constexpr double kWorkPerWorker = 100e3;
// A round planned for a single worker gains nothing from the thread but its create/join
// (~20-50 us) and the interrupt polling: it runs inline when its estimate is below
// kInlineMaxNs (an interrupt then waits at most a few ms).  E.g. a 10-tree classification
// fit on 100 rows (~120 us) no longer starts a thread.
constexpr double kInlineMaxNs = 2e6;

inline int plan_workers(int n_threads, uint64_t n_items, double work_ns) {
  uint64_t w = std::min<uint64_t>(static_cast<uint64_t>(std::max(n_threads, 1)), n_items);
  const double by_work = work_ns / kWorkPerWorker;
  if (by_work < static_cast<double>(w)) w = std::max<uint64_t>(1, static_cast<uint64_t>(by_work));
  return static_cast<int>(w);
}

// Dynamic parallel loop over [0, n_items): items handed out by an atomic counter.
// make_state(worker) builds per-worker scratch inside the worker thread;
// fn(state, item) processes one item.  work_ns: the estimate for plan_workers (the
// default means "large": n_threads workers, never inline).
template <class MakeState, class Fn>
bool parallel_items(uint64_t n_items, int n_threads, std::atomic<bool>& stop, PollFn poll,
                    MakeState&& make_state, Fn&& fn, double work_ns = 1e300) {
  if (n_items == 0) return false;
  if (work_ns < kWorkPerWorker ||  // tiny, or one worker for a short round: inline
      (work_ns < kInlineMaxNs && plan_workers(n_threads, n_items, work_ns) == 1)) {
    auto state = make_state(0);
    for (uint64_t item = 0; item < n_items && !stop.load(std::memory_order_relaxed); ++item)
      fn(state, item);
    return false;
  }
  const int workers = plan_workers(n_threads, n_items, work_ns);
  std::atomic<uint64_t> next{0};
  return run_workers(
      workers, stop,
      [&](int w) {
        auto state = make_state(w);
        for (;;) {
          if (stop.load(std::memory_order_relaxed)) return;
          const uint64_t item = next.fetch_add(1);
          if (item >= n_items) return;
          fn(state, item);
        }
      },
      poll);
}

}  // namespace frf

#endif
