// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

#ifndef CT_RATEUPDATEGUARD_H
#define CT_RATEUPDATEGUARD_H

#include "cantera/base/ctexceptions.h"

namespace Cantera
{

class Kinetics;

// A rate callback can query another mechanism, which can itself have callbacks.
// Reject cycles before reading or modifying any partially updated rate caches.
class RateUpdateGuard
{
public:
    explicit RateUpdateGuard(const Kinetics* kinetics)
        : m_kinetics(kinetics), m_previous(s_active) {
        for (auto frame = m_previous; frame; frame = frame->m_previous) {
            if (frame->m_kinetics == kinetics) {
                throw CanteraError("Kinetics::updateROP",
                    "Cannot recursively evaluate rates for the same kinetics object.");
            }
        }
        s_active = this;
    }

    ~RateUpdateGuard() {
        s_active = m_previous;
    }

    RateUpdateGuard(const RateUpdateGuard&) = delete;
    RateUpdateGuard& operator=(const RateUpdateGuard&) = delete;

private:
    const Kinetics* m_kinetics;
    const RateUpdateGuard* m_previous;
    inline static thread_local const RateUpdateGuard* s_active = nullptr;
};

}

#endif
