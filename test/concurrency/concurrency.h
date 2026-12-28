// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#ifndef CT_TEST_CONCURRENCY_H
#define CT_TEST_CONCURRENCY_H

#include "cantera/base/global.h"
#include "gtest/gtest.h"
#include <exception>
#include <latch>
#include <thread>

namespace Cantera
{

//! Release all workers together and report their exceptions on the test thread.
//! SCons bounds the lifetime of the whole test process, including blocked joins.
template<class Worker>
void runConcurrent(size_t count, Worker worker)
{
    std::latch start(count);
    std::exception_ptr launchError;
    vector<std::exception_ptr> errors(count);
    vector<std::thread> threads;
    threads.reserve(count);
    try {
        for (size_t i = 0; i < count; i++) {
            threads.emplace_back([&, i] {
                start.arrive_and_wait();
                if (launchError) {
                    return;
                }
                try {
                    worker(i);
                } catch (...) {
                    errors[i] = std::current_exception();
                }
                thread_complete();
            });
        }
    } catch (...) {
        // Release waiting threads without running a partial set of workers.
        launchError = std::current_exception();
        start.count_down(count - threads.size());
    }
    for (auto& thread : threads) {
        thread.join();
    }
    if (launchError) {
        std::rethrow_exception(launchError);
    }
    for (size_t i = 0; i < count; i++) {
        if (errors[i]) {
            EXPECT_NO_THROW(std::rethrow_exception(errors[i])) << "Worker " << i;
        }
    }
}

}

#endif
