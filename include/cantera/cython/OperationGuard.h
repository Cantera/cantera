// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#ifndef CT_PYTHON_OPERATION_GUARD_H
#define CT_PYTHON_OPERATION_GUARD_H

#include <condition_variable>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace Cantera
{

enum class PythonOperationKind { Read, Write, Solver };

// Admission to guarded Python binding operations. The bookkeeping mutex is
// released before entering Cantera or Python. One instance lives in _utils.
class PythonOperationGuard
{
public:
    bool tryEnter(PythonOperationKind kind) {
        std::lock_guard lock(m_mutex);
        return acquire(kind);
    }

    void waitAndEnter(PythonOperationKind kind) {
        std::unique_lock lock(m_mutex);
        m_changed.wait(lock, [&] { return acquire(kind); });
    }

    // Func1 also dispatches callbacks from unguarded operations. Only mark a
    // callback if this thread actually holds the guard across the call.
    bool enterCallback() {
        std::lock_guard lock(m_mutex);
        if (m_owner != std::this_thread::get_id()) {
            return false;
        }
        if (++m_callbackDepth == 1) {
            m_changed.notify_all();
        }
        return true;
    }

    void leaveCallback() {
        std::lock_guard lock(m_mutex);
        --m_callbackDepth;
    }

    void leave() {
        std::lock_guard lock(m_mutex);
        if (--m_depth == 0) {
            m_owner = {};
            m_solver = false;
            m_changed.notify_one();
        }
    }

private:
    // Called only under m_mutex. A solver may invoke arbitrary Python code,
    // including a callback waiting on work submitted to a different thread.
    bool acquire(PythonOperationKind kind) {
        auto thread = std::this_thread::get_id();
        if (m_depth && m_owner != thread) {
            if (m_solver) {
                throw std::runtime_error("Another thread is running a guarded reactor solver");
            }
            if (m_callbackDepth) {
                throw std::runtime_error("Another thread is running a guarded Python callback");
            }
            return false;
        }
        if (m_depth && kind != PythonOperationKind::Read) {
            throw std::runtime_error("Cannot re-enter a guarded state change or solver");
        }
        if (!m_depth) {
            m_owner = thread;
            m_solver = kind == PythonOperationKind::Solver;
            if (m_solver) {
                m_changed.notify_all();
            }
        }
        ++m_depth;
        return true;
    }

    std::mutex m_mutex;
    std::condition_variable m_changed;
    std::thread::id m_owner;
    unsigned m_depth = 0;
    unsigned m_callbackDepth = 0;
    bool m_solver = false;
};

}
#endif
