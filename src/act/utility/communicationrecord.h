/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2022-2026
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
#ifndef ACT_COMMUNICATIONRECORD_H
#define ACT_COMMUNICATIONRECORD_H

#include <cstddef>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "act/basics/msg_handler.h"
#include "gromacs/mdtypes/commrec.h"
#include "gromacs/utility/gmxmpi.h"

namespace alexandria
{

/*! \brief Distinguish the node types in use in ACT
 */
enum class NodeType {
    //! Master, also known as the Overlord
    Master,
    //! The process that mediates contacts and does some calculations too
    MiddleMan,
    //! The helper process, only working on low-level calculations
    Helper
};

/*! \brief
 * Enumerated type holding the result status of communication operations
 *
 * \ingroup module_alexandria
 */
enum CommunicationStatus {
    OK        = 6666,
    DONE      = 6789,
    ERROR     = 7777,
    SEND_DATA = 8888,
    RECV_DATA = 9999,
    TWOINIT   = 4567
};

/*!
 * \brief Operation modes of the middleman in train_ff
 * \ingroup module_alexandria
 */
enum class TrainFFMiddlemanMode {
    FITNESS    = 1999,  // Compute fitness and send fitness back
    MUTATION   = 2022,  // Mutate, compute fitness, send parameters and fitness back
    INITIAL    = 2031,  // Compute the fitness of a new individual, also of the test set, send it back
    STATISTICS = 2040,  // Send the statistics of the force computer, see ForceComputerStatistics
    POINTS     = 2050   // Compute the fitness for a list of values of single parameters, send them back, see SensitivityAnalysis
};

/*! \brief Convert a CommunicationStatus to a string
 * \param[in] cs The communication status
 * \return A string corresponding to a CommunicationStatus
 */
const std::string &cs_name(CommunicationStatus cs);

//! \brief Handles the MPI communication between the master, middlemen and helpers
class CommunicationRecord
{
private:
    //! The GROMACS data structure
    t_commrec        *cr_                    = nullptr;
    //! My NodeType
    NodeType          nt_                    = NodeType::Helper;
    //! MPI Communicator for the whole system
    MPI_Comm          mpi_act_world_         = MPI_COMM_NULL;
    /*! \brief MPI Communicator for my local helpers.
     * This corresponds to the rows in the matrix of processors
     */
    MPI_Comm          mpi_act_helpers_       = MPI_COMM_NULL;
    //! My MPI rank
    int               rank_                  = 0;
    //! Total number of MPI ranks
    int               size_                  = 0;
    //! Total number of middlemen (includes the MASTER node)
    /*! \brief The number of middle men in a 2D parallellization
     * Of all the size_ nodes, the middlemen each have
     * nhelper_per_middleman_ = size_/nmiddlemen_ - 1
     * helpers. 
     */
    int               nmiddlemen_            = 0;
    //! Number of helpers per middleman
    int               nhelper_per_middleman_ = 0;
    //! My source for receiving instructions and reporting back to
    int               superior_              = 0;
    //! If I am a middleman, this is my ordinal in the ranks of middlemen
    int               ordinal_               = -1;
    //! My helpers (if any)
    std::vector<int>  helpers_;
    //! All the middlemen (not including the MASTER), as if anyone should care
    std::vector<int>  middlemen_;
    //! Number of individuals, more than the middlemen with a queue, see init
    int               population_           = 0;
    //! Whether I am left over in the layout of the processes, see init
    bool              idle_                  = false;
    /*! \brief Leave the processes that do not work idle
     * The idle processes leave the ACT communicator, such that the others
     * work as if they were all there is, in the order of their ranks.
     * \param[in] nactive The number of processes that work
     * \param[in] active  Whether this process works
     * \return whether this process is idle
     */
    bool leaveIdle(int nactive, bool active);
    //! The number of processes that work on the GPU of this process, 0 if unknown, see setGpuSharing
    int               gpuSharing_            = 0;
    //! The number of idle processes
    int               nidle_                 = 0;
    //! Check whether init has been called
    bool              initCalled_            = false;
    //! Whether the processes prepare as middlemen until init is called, see setProvisionalMiddleman
    bool              provisional_           = false;
    //! Check whether done has been called
    bool              doneCalled_            = false;
    //! Pointer to MsgHandler object
    MsgHandler       *msg_handler_           = nullptr;
    //! Whether broadcasts are packed, see startPackedBcast
    mutable bool              packing_       = false;
    //! The communicator of the packed broadcasts
    mutable MPI_Comm          packComm_      = MPI_COMM_NULL;
    //! The root of the packed broadcasts
    mutable int               packRoot_      = 0;
    //! Whether this process is the root of the packed broadcasts
    mutable bool              packIsRoot_    = false;
    //! The packed data
    mutable std::vector<char> packBuffer_;
    //! Position of the next data to unpack
    mutable size_t            packPosition_  = 0;
    //! Messages sent to each destination since the last synchronous one, see send_low
    mutable std::map<int, int> sendsSinceSync_;
    /*************************************************
     *           LOW LEVEL ROUTINES                  *
     *************************************************/

    /*! Broadcast bytes, or pack or unpack them, see startPackedBcast
     * \param[inout] buf    The data
     * \param[in]    nbytes The number of bytes
     * \param[in]    comm   MPI communicator
     * \param[in]    root   The root of the broadcast
     */
    void bcast_low(void *buf, size_t nbytes, MPI_Comm comm, int root) const;

    /*! Send a buffer to another processor.
     * \param[in] dest    The destination processor
     * \param[in] buf     Pointer to the byte-buffer
     * \param[in] bufsize The size of the buffer in bytes
     */
    void send_low(int dest, const void *buf, int bufsize) const;

    /*! Receive a buffer from another processor.
     * \param[in] src     The source processor
     * \param[in] buf     Pointer to the byte-buffer
     * \param[in] bufsize The size of the buffer in bytes
     */
    void recv_low(int src, void *buf, int bufsize) const;
    /*! \brief Print the values to a file
     * \param[in] fp The file pointer to print to
     */
    void print(FILE *fp);
    //! Check whether init has been called and done has not been called and throw if not
    void check_init_done() const;
    
public:
    /*! \brief Constructor
     * \param[in] msghandler Message handler for debug output, may be nullptr
     */
    CommunicationRecord(MsgHandler *msghandler=nullptr);

    //! \brief Destructor is needed to get rid of commrec
    ~CommunicationRecord();

    /*! \brief Initiate the internal data once and for all.
     * This routine should be called exactly once. 
     * Only constant data can be extracted from this.
     * \param[in] nmiddleman The number of middlemen. Knowing the total 
     *                       number of cores is then sufficient to derive
     *                       the rest.
     * \param[in] nactive    The number of processes that work, for instance
     *                       those of the plan of train_ff -lockstep 0; the
     *                       others are idle. All work if 0 or not less than
     *                       the number of processes.
     * \param[in] active     Whether this process is one of those that work:
     *                       1 or 0, or -1 for the first nactive ranks. The
     *                       master, rank 0, must work.
     * \return Outcome of the initiation.
     */
    CommunicationStatus init(int nmiddleman, int nactive = 0, int active = -1);

    /*! \brief Let the processes other than the master prepare as middlemen, before init
     * For train_ff -lockstep 0 on GPUs, where the tasks of the processes
     * are known only when the master has read the molecules: until then
     * each process reads the force field itself, as a middleman without
     * helpers does, and all processes may communicate. init gives each
     * process its task after all. Called by all processes.
     */
    void setProvisionalMiddleman()
    {
        if (!initCalled_)
        {
            provisional_ = true;
            if (rank_ != 0)
            {
                nt_       = NodeType::MiddleMan;
                superior_ = 0;
            }
        }
    }

    /*! \brief Set the number of processes that work on the GPU of this process
     * For the share of the GPU memory of each, see ACTMiddleMan.
     * \param[in] n The number of processes, including this one
     */
    void setGpuSharing(int n) { gpuSharing_ = n; }

    //! \return the number of processes that work on the GPU of this process, 0 if unknown
    int gpuSharing() const { return gpuSharing_; }
    
    /*! \brief Tell the communication record that we are done.
     * Any additional communication will cause a throw.
     */
    void done()
    {
        doneCalled_ = true;
    }
    
    //! \return my MPI rank
    int rank() const { return rank_; }

    //! \return number of MPI ranks
    int size() const { return size_; }
    
    //! \return whether this is a parallel calculation
    bool isParallelCalc() const { return nhelper_per_middleman_ > 0; }

    //! \return whether there is more than one processor
    bool isParallel() const { return size_ > 1; }
    
    //! \return my helper nodes, or empty vector if none
    const std::vector<int> &helpers() const { return helpers_; }

    /*! \brief The middlemen, not including the master
     * \return the ranks, or an empty vector if none
     */
    const std::vector<int> &middlemen() const { return middlemen_; }

    /*! \brief The number of individuals, see init
     * \return the number of individuals
     */
    int population() const { return population_; }

    /*! \brief Whether the master hands out the individuals from a queue
     * With more individuals than cores/threads, each rank is a middleman
     * without helpers, and the master gives each middleman the next
     * individual as soon as it is done with one, see HybridGAMC::evolve.
     * \return true if so
     */
    bool queue() const { return population_ > nmiddlemen_; }
    
    //! \return communicator for sending to helpers
    MPI_Comm send_helpers() const { return mpi_act_helpers_; }

    //! \return communicator for all cores
    MPI_Comm comm_world() const { return mpi_act_world_; }
    
    /*! \brief Create special communicator for one column in the
     * the node matrix. It includes the master node, allowing to
     * broadcast. The communicator should be freed by the caller.
     * \param[in] column The column number
     * \param[in] superior The master or middleman (if wanted). Default master.
     * \return communicator
     */
    MPI_Comm create_column_comm(int column, int superior = 0) const;

    //! \return communicator for subsystem
    // MPI_Comm comm_subsystem() const { return mpi_act_subsystem_; }

    //! \return my superior node, or -1 if none
    int superior() const { return superior_; }

    //! \return number of middlemen
    int nmiddlemen() const { return nmiddlemen_; }
    
    //! \return number of helpers per middlemen
    int nhelper_per_middleman() const { return nhelper_per_middleman_; }
    
    /*! \brief My first individual
     * \return the ordinal of my first individual, or -1 if I am not a middleman
     */
    int middleManOrdinal() const { return ordinal_; }

    //! \return my NodeType
    NodeType nodeType() const { return nt_; }
    
    //! \return whether I am the master or a middleman
    bool isMasterOrMiddleMan() const { return NodeType::Helper != nt_; }

    //! \return whether I am the master
    bool isMaster() const { return NodeType::Master == nt_; }

    /*! \brief Whether I have no work
     * With fewer individuals than processes that is not a multiple of
     * them, the processes left over are idle. They are not part of
     * comm_world() of the others and should stop after init.
     */
    bool isIdle() const { return idle_; }

    //! \return the number of processes that are idle, see init
    int nIdle() const { return nidle_; }

    //! \return whether I am a middleman
    bool isMiddleMan() const { return NodeType::MiddleMan == nt_; }

    //! \return whether I am the master
    bool isHelper() const { return NodeType::Helper == nt_; }

    //! \return MsgHandler or nullptr if not available
    MsgHandler *mh() const { return msg_handler_; }

    /*************************************************
     *           LOW LEVEL ROUTINES                  *
     *************************************************/
    /*! Broadcast data to helpers or all processors from the master.
     * \param[inout] t    Pointer to data
     * \param[in]    comm MPI communicator
     * \param[in]    root Who is the root of this communicatione
     */
    template<typename T>
    void bcast(T *t, MPI_Comm comm, int root=0) const;

    /*! \brief Pack the broadcasts that follow into a single one
     * Many small broadcasts, such as those of all the data of a molecule,
     * take much longer than a single one with the same data. Until
     * finishPackedBcast is called, the root collects the data of the
     * broadcasts on comm, and the other processes take them from the data
     * they receive here. All processes have to make the same broadcasts in
     * between, and no other broadcasts.
     * \param[in] comm MPI communicator
     * \param[in] root The root of the broadcasts
     */
    void startPackedBcast(MPI_Comm comm, int root = 0) const;

    /*! \brief Finish packing broadcasts, see startPackedBcast
     * The root broadcasts the collected data here.
     */
    void finishPackedBcast() const;

    /*! Send data to another processor.
     * \param[in] dest The destination processor
     * \param[in] t    Pointer to the data
     */
    template<typename T>
    void send(int dest, const T &t) const;
    
    /*! Receive data from another processor.
     * \param[in] src The destination processor
     * \param[in] t   Pointer to the data
     */
    template<typename T>
    void recv(int src, T *t) const;
    
    /*! \brief Calculate the global sum of an array of doubles
     * but only on my act helpers.
     * \param[in]    nr The number of doubles
     * \param[inout] r  The list of doubles input and output
     */
    void sumd_helpers(int    nr, 
                      double r[]) const;
    
    /*! \brief Sum an array of doubles of all processes on the master
     * All processes have to call this. The sum is computed with a
     * reduction, in parallel on the processes, rather than by the master
     * alone.
     * \param[in]    nr The number of doubles
     * \param[inout] r  The doubles, on the master the sum on return,
     *                  on the other processes unchanged
     */
    void sumd_master(int    nr,
                     double r[]) const;

    /*********************************************************
     * Routines to initiate and finalize data transmissions
     *********************************************************/
    /*! \brief Initiate broadcasting data to a processor
     * \param[in] comm The MPI communicator
     * \param[in] root Who is the root for this communication
     * \return CommunicationStatus::OK, if OK
     */
    CommunicationStatus  bcast_data(MPI_Comm comm, int root=0) const;
    
    /*! \brief Initiate sending data to a processor
     * \param[in] dest The destination processor
     * \return CommunicationStatus::SEND_DATA, if OK
     */
    CommunicationStatus send_data(int dest) const;
    
    /*! \brief Finalize sending data to a processor
     * \param[in] dest The destination processor
     * \return CommunicationStatus::OK, if OK
     */
    CommunicationStatus send_done(int dest) const;

    /*! \brief Initiate or finalize receiving data from a processor
     * \param[in] src The source processor
     * \return CommunicationStatus::RECV_DATA, if OK
     */
    CommunicationStatus recv_data(int src) const;

    /*! \brief Wait for a message from any processor
     * The message is not received, that is done with recv from the source.
     * \return the source of the first message
     */
    int probeAny() const;

};

} // namespace alexandria

#endif
