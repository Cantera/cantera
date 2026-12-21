// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "cantera/cython/OperationGuard.h"
#include "gtest/gtest.h"

#include <chrono>
#include <future>

using namespace Cantera;
using namespace std::chrono_literals;

TEST(PythonOperationGuard, callback_wakes_waiting_reader) {
    PythonOperationGuard guard;
    ASSERT_TRUE(guard.tryEnter(PythonOperationKind::Read));
    std::promise<void> started;
    auto reader = std::async(std::launch::async, [&] {
        started.set_value();
        guard.waitAndEnter(PythonOperationKind::Read);
        guard.leave();
    });
    started.get_future().wait();
    EXPECT_EQ(reader.wait_for(50ms), std::future_status::timeout);

    EXPECT_TRUE(guard.enterCallback());
    EXPECT_EQ(reader.wait_for(5s), std::future_status::ready);
    guard.leaveCallback();
    guard.leave();
    EXPECT_THROW(reader.get(), std::runtime_error);
}
