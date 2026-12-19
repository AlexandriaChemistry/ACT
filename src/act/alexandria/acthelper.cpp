/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2014-2026
 *
 * Developers:
 *             Mohammad Mehdi Ghahremanpour, 
 *             Julian Marrades,
 *             Marie-Madeleine Walz,
 *             Paul J. van Maaren, 
 *             David van der Spoel (Project leader)
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, 
 * Boston, MA  02110-1301, USA.
 */
#include <cstddef>
#include <set>
#include <vector>

#include "act/alexandria/loss_function.h"
#include "act/basics/chargemodel.h"
#include "act/basics/dataset.h"
#include "act/basics/msg_handler.h"
#include "act/utility/timings.h"
#include "acthelper.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/stringutil.h"
#include "sensitivity.h"

namespace alexandria
{
    
ACTHelper::ACTHelper(MsgHandler                *msghandler,
                     StaticIndividualInfo      *sii,
                     MolGen                    *mg,
                     double                     shellToler,
                     int                        shellMaxIter,
                     bool                       shellKeep,
                     bool                       gpuResident,
                     ChargeGenerationAlgorithm  algorithm,
                     LossFunction               lossFunction)
{
    double epsilonr;
    epsilonr = sii->forcefield()->epsilonr();
    forceComp_.init(shellToler, shellMaxIter, epsilonr);
    forceComp_.setKeepShells(shellKeep);
    // Not for targets that the processor computes better, see ACMFitnessComputer::gpuWanted
    gpuResident = gpuResident && ACMFitnessComputer::gpuWanted(sii->forcefield(), sii);
    forceComp_.setGpuResident(gpuResident);
    forceComp_.setGpuForces(gpuResident);
    fitComp_.init(msghandler, sii, mg, false, &forceComp_, algorithm, lossFunction);
}

void ACTHelper::run(MsgHandler *msghandler)
{
    static const size_t timer = Timings::instance().index("Helper loop");
    const ScopedTimer   scoped(timer);
    // H E L P E R   N O D E
    CalcDev cd = CalcDev::Compute;
    cd = fitComp_.distributeTasks(cd);
    while (CalcDev::Stop != cd)
    {
        if (msghandler->debug())
        {
            msghandler->writeDebug(gmx::formatString("Received CalcDev %s\n", calcDevName(cd)));
        }
        switch (cd)
        {
        case CalcDev::Parameters:
            {
                // All variables are set by the master or middlemen, but
                // we have to pass something.
                const std::vector<double> dummy;
                const std::set<int> changed;
                // Get the new parameters to evaluate
                fitComp_.distributeParameters(msghandler, &dummy, changed);
            }
            break;
        case CalcDev::Compute:
            // Evaluate on my part of the dataset. The second flag
            // is not used inside the routine for helper, instead a
            // new dataset is distributed from the master or middlemen.
            (void) fitComp_.calcDeviation(msghandler, cd, iMolSelect::Train);
            break;
        case CalcDev::ForgetShells:
            // As the master or middleman, for instance for another individual
            fitComp_.forgetLocalKeptShells();
            break;
        case CalcDev::ComputeAll:
        case CalcDev::Stop:
            gmx_fatal(FARGS, "Incorrect calcdev %s in helper", calcDevName(cd));
            // This should never happen, but without the compiler will complain.
            break;
        }
        cd = fitComp_.distributeTasks(cd);
    }
}

} // namespace alexandria
