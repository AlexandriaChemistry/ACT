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
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "act/basics/dataset.h"
#include "act/ga/genome.h"
#include "act/utility/stringutil.h"
#include "gene_pool.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textreader.h"
#include "gromacs/utility/textwriter.h"

namespace ga
{

std::vector<std::string> GenePool::print() const
{
    std::vector<std::string> out;
    out.emplace_back("Population:");
    int i = 0;
    for (auto &ind : genomes_)
    {
        const auto istr = gmx::formatString("Individual %3d", i++);
        out.push_back(ind.print(istr.c_str()));
    }
    return out;
}

/*! \brief Order of two fitness values
 * A value that is not a number is worse than any number, an infinite one
 * included, and two such values are equal. That keeps the order a strict
 * weak one, as std::sort needs.
 * \param[in] a A fitness
 * \param[in] b Another fitness
 * \return whether a is better, that is lower, than b
 */
static bool betterFitness(double a, double b)
{
    if (std::isnan(b))
    {
        return !std::isnan(a);
    }
    return a < b;
}

void GenePool::sort(iMolSelect ims)
{
    std::sort(genomes_.begin(), genomes_.end(), 
              [ims](const Genome &a, const Genome &b) -> bool
              { 
                  if (a.hasFitness(ims) && b.hasFitness(ims))
                  {
                      return betterFitness(a.fitness(ims), b.fitness(ims));
                  }
                  else
                  {
                      GMX_THROW(gmx::InternalError("Sorting individuals without fitness"));
                  } 
              });
}

size_t GenePool::findBestIndex(const iMolSelect ims) const
{
    // The first genome with a fitness is the best one until a better one
    // is found, whatever its fitness: random parameters between wide
    // bounds can give a chi2 beyond any fixed limit, or one that is not
    // finite. There was a limit of 1e20 here, above which no genome was
    // found and the training stopped with an internal error.
    size_t minIndex   = genomes_.size();
    double minFitness = 0;
    for(size_t i = 0; i < genomes_.size(); i++)
    {
        if (!genomes_[i].hasFitness(ims))
        {
            continue;
        }
        const double fitness = genomes_[i].fitness(ims);
        if (minIndex == genomes_.size() || betterFitness(fitness, minFitness))
        {
            minFitness = fitness;
            minIndex   = i;
        }
    }
    return minIndex;
}

const Genome &GenePool::getBest(const iMolSelect ims) const
{
    const size_t index = findBestIndex(ims);
    if (index >= popSize())
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("None of the %zu genomes has a fitness for the %s set", popSize(), iMolSelectName(ims).c_str()).c_str()));
    }
    return genomes_[index];
}

void GenePool::addGenome(const std::vector<double> &genome, double fitness)
{
    // First time we add a genome, set the genome size
    if (genomes_.empty())
    {
        genomeSize_ = genome.size();
    }
    // At all later additions the genome size should be identical
    if (genome.size() != genomeSize_)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("All genes must be the same length. Expected %zu, got %zu.", genomeSize_, genome.size()).c_str()));
    }
    const FitnessMap fm = { { iMolSelect::Train, fitness } };
    const Genome g(genome, fm);
    genomes_.push_back(g);
}

void GenePool::addGenome(const Genome &genome)
{
    // First time we add a genome, set the genome size
    if (genomes_.empty())
    {
        genomeSize_ = genome.bases().size();
    }
    // At all later additions the genome size should be identical
    if (genome.nBase() != genomeSize_)
    {
        GMX_THROW(gmx::InternalError(gmx::formatString("All genes must be the same length. Expected %zu, got %zu.", genomeSize_, genome.nBase()).c_str()));
    }
    genomes_.push_back(genome);
}

void GenePool::dump(gmx::TextWriter *tw,
                    const std::string &message) const
{
    if (!tw)
    {
        return;
    }
    tw->writeLine(message);
    for(const auto &p : genomes_)
    {
        tw->writeLine(p.print(""));
    }
}

std::vector<double> GenePool::min() const
{
    std::vector<double> vec(genomeSize_, 1e12);
    for (size_t i = 0; i < genomeSize_; i++)
    {
        for (size_t j = 0; j < popSize(); j++)
        {
            vec[i] = std::min(vec[i], genomes_[j].base(i));
        }
    }
    return vec;
}

std::vector<double> GenePool::max() const
{
    std::vector<double> vec(genomeSize_, -1e12);
    for (size_t i = 0; i < genomeSize_; i++)
    {
        for (size_t j = 0; j < popSize(); j++)
        {
            vec[i] = std::max(vec[i], genomes_[j].base(i));
        }
    }
    return vec;
}

std::vector<double> GenePool::mean() const
{
    std::vector<double> vec(genomeSize_);
    for (size_t i = 0; i < genomeSize_; i++)
    {
        double sum = 0;
        for (size_t j = 0; j < popSize(); j++)
        {
            sum += genomes_[j].base(i);
        }
        vec[i] = sum / static_cast<double>(popSize());
    }
    return vec;
}

std::vector<double> GenePool::stdev(const std::vector<double> &mean) const
{
    std::vector<double> vec(genomeSize_);
    for (size_t i = 0; i < genomeSize_; i++)
    {
        double sum = 0;
        for (size_t j = 0; j < popSize(); j++)
        {
            sum += (genomes_[j].base(i)-mean[i])*(genomes_[j].base(i)-mean[i]);
        }
        vec[i] = sqrt(sum / static_cast<double>(popSize()));
    }
    return vec;
}

std::vector<double> GenePool::median() const
{
    std::vector<double> vec(genomeSize_);
    size_t popsize = popSize();
    std::vector<double> values(popsize);
    for (size_t i = 0; i < genomeSize_; i++)
    {
        for (size_t j = 0; j < popsize; j++)
        {
            values[j] = genomes_[j].base(i);
        }
        std::sort(values.begin(), values.end());
        // Remember that popsize can be odd in MCMC
        if (popsize % 2 != 0)
        {
            vec[i] = values[popsize/2];
        }
        else
        {
            vec[i] = (values[popsize/2 - 1]+values[popsize/2])/2.0;
        }
    }
    return vec;
}

void GenePool::read(const std::string &fileName)
{
    gmx::TextReader tr(fileName);
    // Reset existing genome if present
    genomes_.clear();
    genomeSize_ = 0;
    std::string line;
    int lineNumber = 0;
    while (tr.readLine(&line))
    {
        lineNumber += 1;
        const auto words = split(line, ' ');
        if (0 == genomeSize_)
        {
            genomeSize_ = words.size();
        }
        if (genomeSize_ != words.size())
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Inconsistent input in %s. Expected %lu elements on line %d but found %lu\n", fileName.c_str(), genomeSize_, lineNumber, words.size()).c_str()));
        }
        Genome g;
        int    iw = 0;
        for(const auto &w : words)
        {
            iw += 1;
            try
            {
                std::size_t pos;
                double d = std::stod(w, &pos);
                g.addBase(d);
            }
            catch (std::invalid_argument const &ex)
            {
                GMX_THROW(gmx::InvalidInputError(gmx::formatString("Something wrong '%s' with element %d '%s' on line %d in %s\n", 
                                                                   ex.what(), iw, w.c_str(), lineNumber, fileName.c_str()).c_str()));
            }
            catch (std::out_of_range const &ex)
            {
                GMX_THROW(gmx::InvalidInputError(gmx::formatString("Value '%s' out of range for element %d on line %d in %s\n", ex.what(), iw, lineNumber, fileName.c_str()).c_str()));
            }
        }
        g.setFitness(iMolSelect::Train, 1e12);
        g.setFitness(iMolSelect::Test, 1e12);
        genomes_.push_back(std::move(g));
    }
}

void GenePool::write(const std::string &fileName) const
{
    auto tw = gmx::TextWriter(fileName);
    for(const auto &g : genomes_)
    {
        std::string line;
        for(const auto &b : g.bases())
        {
            // All digits, such that the genomes read back are the same
            line += gmx::formatString(" %.17g", b);
        }
        tw.writeString(line);
        tw.ensureLineBreak();
    }
}

} // namespace ga
