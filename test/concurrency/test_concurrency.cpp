// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#include "concurrency.h"
#include "cantera/numerics/Func1Factory.h"
#include "cantera/thermo/ThermoFactory.h"

using namespace Cantera;

TEST(Concurrency, factoryRegistration)
{
    // Run in a fresh process so both singleton constructors register a factory.
    ThermoFactory* thermo = nullptr;
    Func1Factory* func = nullptr;
    runConcurrent(2, [&](size_t i) {
        if (i == 0) {
            thermo = ThermoFactory::factory();
        } else {
            func = Func1Factory::factory();
        }
    });
    ASSERT_NE(thermo, nullptr);
    ASSERT_NE(func, nullptr);

    // Mark both instances. A new factory can reuse the same address, but it
    // should never retain an alias added before appdelete().
    thermo->addAlias("ideal-gas", "test-gas");
    func->addAlias("sin", "test-sin");
    appdelete();

    thermo = ThermoFactory::factory();
    func = Func1Factory::factory();
    EXPECT_TRUE(thermo->exists("ideal-gas"));
    EXPECT_TRUE(func->exists("sin"));
    EXPECT_FALSE(thermo->exists("test-gas"));
    EXPECT_FALSE(func->exists("test-sin"));
}

int main(int argc, char** argv)
{
    testing::InitGoogleTest(&argc, argv);
    Cantera::make_deprecation_warnings_fatal();
    int result = RUN_ALL_TESTS();
    Cantera::appdelete();
    return result;
}
