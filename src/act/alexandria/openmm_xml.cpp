/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2021-2026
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

/*! \internal \brief
 * Implements part of the alexandria program.
 * \author Marie-Madeleine Walz <marie-madeleine.walz@icm.uu.se>
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <libxml/tree.h>
#include <libxml/xmlstring.h>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "act/alexandria/pdbwriter.h"
#include "act/basics/act_particle.h"
#include "act/basics/allmols.h"
#include "act/basics/identifier.h"
#include "act/basics/interactiontype.h"
#include "act/basics/msg_handler.h"
#include "act/basics/mutability.h"
#include "act/forcefield/combinationkernels.h"
#include "act/forcefield/combinationrules.h"
#include "act/forcefield/forcefield.h"
#include "act/forcefield/forcefield_parameter.h"
#include "act/forcefield/forcefield_parameterlist.h"
#include "act/forcefield/forcefield_parametername.h"
#include "act/forcefield/particletype.h"
#include "act/forcefield/potential.h"
#include "act/topology/actmol.h"
#include "act/topology/topology.h"
#include "act/utility/xml_util.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/stringutil.h"
#include "openmm_xml.h"

namespace alexandria
{

//! Obsolete
static int minTrain(const ForceFieldParameterMap &ffpm)
{
    //! \todo Remove or implement something that works.
    return 1;
    unsigned int mintrain = 0;
    for(const auto &p : ffpm)
    {
        auto ntrain = p.second.ntrain();
        if (p.second.mutability() == Mutability::Fixed)
        {
            ntrain = 1;
        }
        if (mintrain == 0)
        {
            mintrain = ntrain;
        }
        else
        {
            mintrain = std::min(mintrain, ntrain);
        }
    }
    return mintrain;
}

/*! \brief The different entry types that can be found
 *! \todo: Comment each element
 * xmlEntryOpenMM defines the keys that are in the xmlyyyOpenMM map
 * xmlyyyOpenMM is the map listing value and key used for the OpenMM xml file
 * exml_names returns string value upon calling function and submitting the key 
 * addSpecOption adds specific option for an atomtype 
 * addShell adds shell particle for a specific core atomtype
 * addXmlForceField creates the xml tree ForceField, it consists of Atomtypes, 
 * Residues, HarmonicBondForce, HarmonicAngleForce, CustomNonBondedForce, NonBondedForce, CustomBondForce and DrudeForce.
 * !!! The order of the parameters is in certain forces (e.g. CustomNonBondedForce) very important; reordering might break the force field in OpenMM!!!
 * writeOpenMM
 */

enum class xmlEntryOpenMM {
    FORCEFIELD,
    ATOMTYPES,
    TYPE,
    NAME,
    CLASS,
    ELEMENT,
    MASS,
    RESIDUES,
    RESIDUE,
    ATOM_RES,
    VSITE_RES,
    CHARGE_RES,
    TYPE_RES,
    BOND_RES,
    BONDORDER,
    ATOMNAME1_RES,
    ATOMNAME2_RES,
    EXTERNALBOND_RES,
    ATOMNAME_RES,
    VIRTUALSITE,
    SITENAME,
    WEIGHT1,
    WEIGHT2,
    WEIGHT3,
    HARMONICBONDFORCE,
    CLASS1,
    CLASS2,
    CLASS3,
    CLASS4,
    TYPE1,
    TYPE2,
    TYPE3,
    TYPE4,
    LENGTH,
    K,
    HARMONICANGLEFORCE,
    ANGLE_CLASS,
    ANGLE_VALUE,
    VSITE2_CLASS,
    VSITE3_CLASS,
    AMOEBA_UB_FORCE,
    UREY_BRADLEY_FORCE,
    CUSTOMBONDFORCE,
    ENERGY,
    GLOBALPARAMETER,
    DEFAULTVALUE,
    PERBONDPARAMETER, 
    CUSTOMANGLEFORCE,
    PERANGLEPARAMETER,
    RBTORSIONFORCE,
    PERIODICTORSIONFORCE,
    CUSTOMTORSIONFORCE,
    NONBONDEDFORCE,
    PERTORSIONPARAMETER,
    PROPER,
    IMPROPER,
    CUSTOMNONBONDEDFORCE,
    PERPARTICLEPARAMETER,
    CUSTOMMANYPARTICLEFORCE,
    USEATTRIBUTEFROMRESIDUE,
    DRUDEFORCE,
    PARTICLE,
    SCRIPT
};

//! Map from string to xml element
std::map<const std::string, xmlEntryOpenMM> xmlyyyOpenMM =
{
    { "ForceField",                xmlEntryOpenMM::FORCEFIELD       },
    { "AtomTypes",                 xmlEntryOpenMM::ATOMTYPES        },
    { "Type",                      xmlEntryOpenMM::TYPE             },
    { "name",                      xmlEntryOpenMM::NAME             },
    { "class",                     xmlEntryOpenMM::CLASS            },
    { "element",                   xmlEntryOpenMM::ELEMENT          },
    { "mass",                      xmlEntryOpenMM::MASS             },
    { "Residues",                  xmlEntryOpenMM::RESIDUES         },
    { "Residue",                   xmlEntryOpenMM::RESIDUE          },
    { "Atom",                      xmlEntryOpenMM::ATOM_RES         },
    { "VirtualSite",               xmlEntryOpenMM::VSITE_RES        },
    { "charge",                    xmlEntryOpenMM::CHARGE_RES       },
    { "type",                      xmlEntryOpenMM::TYPE_RES         },
    { "Bond",                      xmlEntryOpenMM::BOND_RES         },
    { "bondorder",                 xmlEntryOpenMM::BONDORDER        },
    { "atomName1",                 xmlEntryOpenMM::ATOMNAME1_RES    },
    { "atomName2",                 xmlEntryOpenMM::ATOMNAME2_RES    },
    { "ExternalBond",              xmlEntryOpenMM::EXTERNALBOND_RES },
    { "atomName",                  xmlEntryOpenMM::ATOMNAME_RES     },
    { "VirtualSite",               xmlEntryOpenMM::VIRTUALSITE      },
    { "siteName",                  xmlEntryOpenMM::SITENAME         },
    { "weight1",                   xmlEntryOpenMM::WEIGHT1            },
    { "weight2",                   xmlEntryOpenMM::WEIGHT2            },
    { "weight3",                   xmlEntryOpenMM::WEIGHT3            },
    { "HarmonicBondForce",         xmlEntryOpenMM::HARMONICBONDFORCE  },
    { "class1",                    xmlEntryOpenMM::CLASS1             },
    { "class2",                    xmlEntryOpenMM::CLASS2             },
    { "class3",                    xmlEntryOpenMM::CLASS3             },
    { "class4",                    xmlEntryOpenMM::CLASS4             },
    { "type1",                     xmlEntryOpenMM::TYPE1             },
    { "type2",                     xmlEntryOpenMM::TYPE2             },
    { "type3",                     xmlEntryOpenMM::TYPE3             },
    { "type4",                     xmlEntryOpenMM::TYPE4             },
    { "length",                    xmlEntryOpenMM::LENGTH             },
    { "k",                         xmlEntryOpenMM::K                  },
    { "HarmonicAngleForce",        xmlEntryOpenMM::HARMONICANGLEFORCE },
    { "Angle",                     xmlEntryOpenMM::ANGLE_CLASS        },
    { "angle",                     xmlEntryOpenMM::ANGLE_VALUE        },
    { "Vsite2",                    xmlEntryOpenMM::VSITE2_CLASS       },
    { "Vsite3",                    xmlEntryOpenMM::VSITE3_CLASS       },
    { "AmoebaUreyBradleyForce",    xmlEntryOpenMM::AMOEBA_UB_FORCE    },
    { "UreyBradley",               xmlEntryOpenMM::UREY_BRADLEY_FORCE },
    { "CustomBondForce",           xmlEntryOpenMM::CUSTOMBONDFORCE    },
    { "energy",                    xmlEntryOpenMM::ENERGY             },
    { "GlobalParameter",           xmlEntryOpenMM::GLOBALPARAMETER    },
    { "defaultValue",              xmlEntryOpenMM::DEFAULTVALUE       },
    { "PerBondParameter",          xmlEntryOpenMM::PERBONDPARAMETER   },   
    { "CustomAngleForce",          xmlEntryOpenMM::CUSTOMANGLEFORCE   },
    { "PerAngleParameter",         xmlEntryOpenMM::PERANGLEPARAMETER  },
    { "RBTorsionForce",            xmlEntryOpenMM::RBTORSIONFORCE     },
    { "PeriodicTorsionForce",      xmlEntryOpenMM::PERIODICTORSIONFORCE },
    { "CustomTorsionForce",        xmlEntryOpenMM::CUSTOMTORSIONFORCE },
    { "PerTorsionParameter",       xmlEntryOpenMM::PERTORSIONPARAMETER },
    { "Proper",                    xmlEntryOpenMM::PROPER             },
    { "Improper",                  xmlEntryOpenMM::IMPROPER           },
    { "CustomNonbondedForce",      xmlEntryOpenMM::CUSTOMNONBONDEDFORCE },
    { "NonbondedForce",            xmlEntryOpenMM::NONBONDEDFORCE },
    { "PerParticleParameter",      xmlEntryOpenMM::PERPARTICLEPARAMETER },
    { "CustomManyParticleForce",   xmlEntryOpenMM::CUSTOMMANYPARTICLEFORCE },
    { "UseAttributeFromResidue",   xmlEntryOpenMM::USEATTRIBUTEFROMRESIDUE },
    { "DrudeForce",                xmlEntryOpenMM::DRUDEFORCE              },
    { "Particle",                  xmlEntryOpenMM::PARTICLE                },
    { "Script",                    xmlEntryOpenMM::SCRIPT                  }
};

//! Map xml element to string
std::map<xmlEntryOpenMM, const std::string> rmapyyyOpenMM = {};

//! Map xml element to string, will make lookup table at the first call
static const char *exml_names(xmlEntryOpenMM xmlOpenMM)
{
    if (rmapyyyOpenMM.empty())
    {
        for (auto &iter : xmlyyyOpenMM)
        {
            rmapyyyOpenMM.insert({iter.second, iter.first});
        }
    }
    return rmapyyyOpenMM[xmlOpenMM].c_str();
}

//! \brief List of OpenMM classes
std::vector<xmlEntryOpenMM> class_vec = {xmlEntryOpenMM::CLASS1, xmlEntryOpenMM::CLASS2, xmlEntryOpenMM::CLASS3, xmlEntryOpenMM::CLASS4};
//! \brief List of OpenMM types
std::vector<xmlEntryOpenMM> type_vec  = {xmlEntryOpenMM::TYPE1, xmlEntryOpenMM::TYPE2, xmlEntryOpenMM::TYPE3, xmlEntryOpenMM::TYPE4}; 

//! \return String with index attached for OpenMM ffs
static std::string nameIndex(const std::string &name, int index)
{
    std::string ni = name + gmx::formatString("_%d", index);
    return ni;
}

//! \return the index of the real atom associated with index
static int tellme_RealAtom(int                         index, 
                           const std::vector<ActAtom> &myatoms)
{
	int        realAtoms     = 0;
	size_t key_index = index;
	int result = -1;

	for (size_t i = 0; i < myatoms.size(); i++)
    {
		if (myatoms[i].pType() == ActParticle::Atom || myatoms[i].pType() == ActParticle::Vsite)
		{
			realAtoms = realAtoms + 1;
		}
		if (i == key_index)
        { 
            result = realAtoms;
        }
    }
	return result;
}

typedef struct {
    //! OpenMM type of the Drude particle (shell)
    std::string drude;
    //! OpenMM type of the parent atom
    std::string atom;
    //! Force constant of the quartic hyperpolarization term
    double      fchyper;
    //! Shell-atom distance beyond which the hyperpolarization term acts
    double      rhyper;
} t_hyper_stuff;

//! \brief A shell and its parent particle, with their ACT and OpenMM types
struct DrudeParticle
{
    //! Force field type of the parent
    std::string parentType;
    //! OpenMM type of the parent
    std::string parentOpenMMType;
    //! OpenMM type of the shell
    std::string shellOpenMMType;
};

/*! Put code in class for easier structuring
 */
class OpenMMWriter
{
private:
    //! Mass of the drude particle
    double mDrude_                = 0.1;
    //! Whether or not to add numbers to atomtypes
    bool   addNumbersToAtomTypes_ = true;
    //! Minimum number of training points needed to specify output
    int    ntrain_                = 1;
    //! Number of exclusions, should be the same for all forces
    int    nexcl_                 = -1;
    //! The residue name for the InChi of each compound
    std::map<std::string, std::string> residueNames_;
    //! Mapping from InteractionType to xml branch
    std::map<InteractionType, xmlNodePtr> xmlMap_;
    /*! The force with the constants of the harmonic bonds (bondenergy),
     * which the HarmonicBondForce of OpenMM does not have. Only made if a
     * bond has such a constant.
     */
    xmlNodePtr                            bondEnergyPtr_ = nullptr;
    //! The OpenMM class of each OpenMM atom type
    std::map<std::string, std::string>    typeClass_;
    /*! The row of the charge of each OpenMM atom type, for Slater charges.
     * It is the row of the particles in the molecules, in which a shell
     * has the row of its atom, whatever the row of its particle type.
     */
    std::map<std::string, int>            chargeRow_;
    /*! \brief Store the row of the charge of an OpenMM atom type
     * \param[in] msghandler For an error if the type has another row already
     * \param[in] openMMtype The OpenMM atom type
     * \param[in] row        The row of a particle of that type
     */
    void setChargeRow(MsgHandler        *msghandler,
                      const std::string &openMMtype,
                      int                row);
    /*! The classes of the angles with an energy expression that are not
     * the same in both directions, in the order of their parameters, for
     * each potential
     */
    std::map<Potential, std::set<std::vector<std::string>>> orderedAngles_;
    //! Add a mass to a parent
    void addXmlElemMass(xmlNodePtr          parent,
                        const ForceField   *pd,
                        const ParticleType *aType);
    //! Add the bonds to a residue
    void addXmlResidueBonds(xmlNodePtr           residuePtr,
                            const ForceField    *pd,
                            const Topology      *topol);
    //! Add bond atoms
    void addBondAtoms(xmlNodePtr                      parent,
                      const std::vector<std::string> &atoms);
    //! Add hyperpol script and data
    void addHyperScript(xmlNodePtr parent,
                        const std::vector<std::string> &atoms);
    //! Add nonbonded potential
    void addXmlNonbonded(MsgHandler                      *msghandler,
                         xmlNodePtr                       parent,
                         const ForceField                *pd,
                         const std::map<std::string, int> &ffTypeMap);
    //! Add special forces
    void addXmlSpecial(xmlNodePtr                       parent,
                       const ForceField                *pd,
                       const std::map<std::string, int> &ffTypeMap);

    /*! \brief Add an xml entry for a bonded interaction
     * \param[in] parent      The xml node to add to
     * \param[in] xmlEntry    The type of entry to add
     * \param[in] atoms       The atom names or classes of the interaction
     * \param[in] param_names Names of the parameters, entries that are
     *                        nullptr are not written
     * \param[in] params      Values of the parameters
     */
    void addXmlBond(xmlNodePtr                       parent,
                    xmlEntryOpenMM                   xmlEntry,
                    const std::vector<std::string>  &atoms,
                    const std::vector<const char *> &param_names,
                    const std::vector<double>       &params);
    /*! \brief Add a python script that adds a quartic hyperpolarization
     * force step(r-rhyper)*fchyper*(r-rhyper)^4 between Drude particles
     * and their parents to the OpenMM system
     * \param[in] parent The xml node to add to
     * \param[in] stuff  The hyperpolarization parameters per Drude-atom type pair
     */
    void addXmlHyper(xmlNodePtr                        parent,
                     const std::vector<t_hyper_stuff> &stuff);
    /*! \brief Finish the angle forces that have an energy expression, see
     * customAngleForce(). Forces without angles are taken out. If there
     * are any left, a python script is added that turns each of them into
     * a CustomCompoundBondForce with the same energy expression,
     * parameters and angles, since the CustomAngleForce of OpenMM cannot
     * evaluate distances between the atoms. The script puts the atoms of
     * each angle in the order of the parameters, which OpenMM does not do
     * if it finds the parameters of an angle in the reverse direction.
     * \param[in] parent The xml node to add the script to
     * \param[in] pd     The force field
     */
    void addXmlAngleScript(xmlNodePtr        parent,
                           const ForceField *pd);
    /*! \brief Take out the force for the harmonic improper dihedrals if
     * the compounds have none
     * \param[in] pd The force field
     */
    void removeEmptyImpropers(const ForceField *pd);
    /*! \brief Add the Drude particle interaction energy parameters
     * \param[in] parent    The xml node to add to
     * \param[in] pd        The force field
     * \param[in] particles The shells and their parents
     * \param[in] epsr_fac  Scaling factor for the charges
     */
    void addXmlPolarization(xmlNodePtr                         parent,
                            const ForceField                  *pd,
                            const std::vector<DrudeParticle>  &particles,
                            double                             epsr_fac);
    //! Add a complete force field for the molecules
    void addXmlForceField(MsgHandler                *msghandler,
                          xmlNodePtr                 parent,
                          const ForceField          *pd,
                          const std::vector<ACTMol> &actmols);
    /*! \brief Add topology entries
     * \param[in]    msghandler    For errors, about what OpenMM does not support
     * \param[in]    pd            The force field
     * \param[inout] BondClassUsed The bond classes written so far
     * \param[in]    topology      The topology of the molecule
     * \param[in]    molname       The name of the molecule, for errors
     */
    void addTopologyEntries(MsgHandler                                        *msghandler,
                            const ForceField                                  *pd,
                            std::map<InteractionType, std::set<std::string> > *BondClassUsed,
                            const Topology                                    *topology,
                            const std::string                                 &molname);
    //! Generate internal structures
    void makeXmlMap(xmlNodePtr        parent,
                    const ForceField *pd);
    //! Set the number of exclusions
    void setNexcl(int nexcl);
    //! \return the number of exclusions
    int nexcl() const { return nexcl_; }

public:
    /*! \brief Constructor
     * \param[in] mDrude            Drude mass
     * \param[in] addNumbersToAtoms Whether or not to add numbers to atom names
     * \param[in] ntrain            Minimum number of training data allowed per parameter to use it
     * \param[in] residueNames      The residue name for the InChi of each compound
     */
    OpenMMWriter(double                                    mDrude,
                 bool                                      addNumbersToAtoms,
                 int                                       ntrain,
                 const std::map<std::string, std::string> &residueNames)
        : mDrude_(mDrude), addNumbersToAtomTypes_(addNumbersToAtoms), ntrain_(ntrain),
          residueNames_(residueNames)
    {
    }
    
    /*! \brief Do the writing of the force field file
     * \param[in] msghandler For wirting warnings etc.
     * \param[in] fileName   The name of the file
     * \param[in] pd         The ACT force field
     * \param[in] actmols    The ACT molecules
     */
    void writeXml(MsgHandler                *msghandler,
                  const std::string         &fileName,
                  const ForceField          *pd,
                  const std::vector<ACTMol> &actmols);

};

/*! \brief Add a mass, in six decimals
 * OpenMM takes the mass of a shell from its atom, or from its virtual
 * site, which has to end up with a mass of exactly zero. The mass of the
 * shells that the user gives is a single precision number if ACT is
 * built in single precision, 0.1 is then 0.1000000015, and the difference
 * with the 0.1 that the user gives to OpenMM is a mass of the virtual
 * site, which stops OpenMM.
 * \param[in] parent The atom type
 * \param[in] mass   The mass
 */
static void addXmlMass(xmlNodePtr parent,
                       double     mass)
{
    add_xml_double(parent, exml_names(xmlEntryOpenMM::MASS), std::round(mass*1e6)/1e6);
}

void OpenMMWriter::addXmlElemMass(xmlNodePtr          parent,
                                  const ForceField   *pd,
                                  const ParticleType *aType)
{
    const std::string poltype("poltype");
    switch (aType->apType())
    {
    case ActParticle::Atom:
        {
            add_xml_char(parent, exml_names(xmlEntryOpenMM::ELEMENT),
                         aType->element().c_str());
            double mAtom = aType->mass();
            if (aType->hasOption(poltype))
            {
                // Will throw if the drude particle does not exist
                auto drude = pd->findParticleType(aType->optionValue(poltype));
                // If drude has a mass in the input, add it to the atom,
                // then subtract mDrude from it, but only if it was specified
                // on the command line.
                if (mDrude_ > 0)
                {
                    mAtom = mAtom + drude->mass() - mDrude_;
                }
            }
            addXmlMass(parent, mAtom);
        }
        break;
    case ActParticle::Shell:
        // All drudes get the same mass if specified on the command line
        if (mDrude_ > 0)
        {
            addXmlMass(parent, mDrude_);
        }
        else
        {
            addXmlMass(parent, aType->mass());
        }
        break;
    case ActParticle::Vsite:
        if (0 != aType->mass())
        {
            fprintf(stderr, "Warning: mass should be zero for vsites in OpenMM, not %g. Setting it to zero.\n", aType->mass());
        }
        add_xml_double(parent, exml_names(xmlEntryOpenMM::MASS), 0.0);
        break;
    default:
        GMX_THROW(gmx::InternalError("Don't know what to do. Help!\n"));
    }
}

//! Add a bond to a residue
static void addXmlResidueBond(xmlNodePtr         residuePtr,
                              const std::string &atom1,
                              const std::string &atom2)
{
    auto baby = add_xml_child(residuePtr, exml_names(xmlEntryOpenMM::BOND_RES));
    add_xml_char(baby, exml_names(xmlEntryOpenMM::ATOMNAME1_RES), 
                 atom1.c_str());
    add_xml_char(baby, exml_names(xmlEntryOpenMM::ATOMNAME2_RES),
                 atom2.c_str()); 
}

void OpenMMWriter::setNexcl(int nexcl)
{
    if (nexcl_ == -1)
    {
        nexcl_ = nexcl;
    }
    else if (nexcl_ != nexcl)
    {
        GMX_THROW(gmx::InvalidInputError(gmx::formatString("In OpenMM all CustomNonbonded forces must have the same number of exclusions. You specified %d in one place and %d in another.", nexcl_, nexcl).c_str()));
    }
}

void OpenMMWriter::addXmlResidueBonds(xmlNodePtr        residuePtr,
                                      const ForceField *pd, 
                                      const Topology   *topol)
{
    auto itbonds = InteractionType::BONDS;
    if (pd->interactionPresent(itbonds))
    {

        if (topol->hasEntry(itbonds))
        {
            auto names = particleNames(topol->atoms());
            for(const auto &topentry : topol->entry(itbonds))
            {
                addXmlResidueBond(residuePtr,
                                  names[topentry->atomIndex(0)],
                                  names[topentry->atomIndex(1)]);
            }
        }
    }
}

void OpenMMWriter::addBondAtoms(xmlNodePtr                      parent,
                                const std::vector<std::string> &atoms)
{
    for (size_t i = 0; i < atoms.size(); i++)
    {
        add_xml_char(parent, exml_names(class_vec[i]), atoms[i].c_str());
    }
}

void OpenMMWriter::addXmlBond(xmlNodePtr                       parent,
                              xmlEntryOpenMM                   xmlEntry,
                              const std::vector<std::string>  &atoms,
                              const std::vector<const char *> &param_names,
                              const std::vector<double>       &params)
{
    // Add some bond parameters
    auto grandchild3 = add_xml_child(parent, exml_names(xmlEntry));
                    
    addBondAtoms(grandchild3, atoms);
    for(size_t i = 0; i < params.size(); i++)
    {
        if (param_names[i])
        {
            add_xml_double(grandchild3, param_names[i], params[i]);
        }
    }
}

void OpenMMWriter::addXmlHyper(xmlNodePtr                        parent,
                               const std::vector<t_hyper_stuff> &stuff)
{
    std::string script;
    script += "import openmm\n";
    script += "hyper_table = {\n";
    script += "    # Drude     Atom       [ fchyper, rhyper ]\n";
    for(const auto &s : stuff)
    {
        script += gmx::formatString("    ( \"%s\", \"%s\" ) : [ %g, %g ],\n",
                                    s.drude.c_str(), s.atom.c_str(), s.fchyper, s.rhyper);
    }
    script += "}\n";
    // Now collect information from the system setup
    script += "atom_types = [data.atomType[atom] for atom in data.atoms]\n";
    script += "drude      = next(f for f in sys.getForces() if isinstance(f, openmm.DrudeForce))\n";
    // Create our special hyperpolarisation
    script += "hyper      = openmm.CustomBondForce(\"step(r-rhyper)*fchyper*(r-rhyper)^4\")\n";
    script += "hyper.addPerBondParameter(\"fchyper\")\n";
    script += "hyper.addPerBondParameter(\"rhyper\")\n";
    script += "hyper.setName(\"HyperPolarisation\")\n";

    script += "nhyper = 0\n";
    script += "for i in range(drude.getNumParticles()):\n";
    script += "    # p = (drude, parent, p2, p3, p4, q, alpha, a12, a34)\n";
    script += "    p = drude.getParticleParameters(i)\n";
    script += "    drude_parent = ( atom_types[p[0]], atom_types[p[1]] )\n";
    script += "    if drude_parent in hyper_table:\n";
    script += "        hyper.addBond(p[0], p[1], hyper_table[drude_parent])\n";
    script += "        nhyper += 1\n";
    script += "# Uncomment next two lines for debugging\n";
    script += "#    else:\n";
    script += "#        print(f\"drude_parent {drude_parent} not found in ForceField\")\n";
    script += "if nhyper > 0:\n";
    script += "    sys.addForce(hyper)\n";
    add_xml_child_val(parent, exml_names(xmlEntryOpenMM::SCRIPT), script.c_str());
}

/*! \brief Tell whether the angles of a potential are written as a
 * CustomAngleForce with the energy expression of the potential. Since
 * these expressions use the distances between the atoms, the forces are
 * turned into a CustomCompoundBondForce by a script in the file.
 * \param[in] p The potential
 * \return true if so
 */
static bool customAngleForce(Potential p)
{
    return (Potential::LINEAR_ANGLES == p ||
            Potential::UREY_BRADLEY_ANGLES == p ||
            Potential::CROSS_BOND_ANGLES == p);
}

void OpenMMWriter::addXmlAngleScript(xmlNodePtr        parent,
                                     const ForceField *pd)
{
    bool present = false;
    for (auto node = xmlMap_.begin(); node != xmlMap_.end(); )
    {
        if (!pd->interactionPresent(node->first) ||
            !customAngleForce(pd->findForcesConst(node->first).potential()))
        {
            ++node;
            continue;
        }
        bool haveAngles = false;
        for (auto child = node->second->children; child && !haveAngles; child = child->next)
        {
            haveAngles = (XML_ELEMENT_NODE == child->type &&
                          xmlStrEqual(child->name, BAD_CAST exml_names(xmlEntryOpenMM::ANGLE_CLASS)));
        }
        if (haveAngles)
        {
            present = true;
            ++node;
        }
        else
        {
            // OpenMM cannot make sense of the expression of a force
            // without angles either.
            xmlUnlinkNode(node->second);
            xmlFreeNode(node->second);
            node = xmlMap_.erase(node);
        }
    }
    if (!present)
    {
        return;
    }
    // The classes of the atom types in the angles that have a direction
    std::set<std::string> classes;
    for (const auto &potential : orderedAngles_)
    {
        for (const auto &oa : potential.second)
        {
            classes.insert(oa.begin(), oa.end());
        }
    }
    std::string script;
    script += "import openmm\n";
    script += "# The CustomAngleForce of OpenMM knows the angle theta only. The angle\n";
    script += "# potentials that need the distances between the atoms are therefore\n";
    script += "# turned into a CustomCompoundBondForce here, with the same energy\n";
    script += "# expression, parameters and angles.\n";
    script += "# OpenMM finds the parameters of an angle in either direction, but it\n";
    script += "# keeps the order of the atoms. The angles below are not the same in\n";
    script += "# both directions: their atoms have to be in this order of the classes,\n";
    script += "# which are given for each potential.\n";
    script += "atom_class = {\n";
    for (const auto &tc : typeClass_)
    {
        if (classes.end() != classes.find(tc.second))
        {
            script += gmx::formatString("    \"%s\": \"%s\",\n", tc.first.c_str(), tc.second.c_str());
        }
    }
    script += "}\n";
    script += "ordered = {\n";
    for (const auto &potential : orderedAngles_)
    {
        script += gmx::formatString("    \"%s\": [\n", potentialToString(potential.first).c_str());
        for (const auto &oa : potential.second)
        {
            script += gmx::formatString("        ( \"%s\", \"%s\", \"%s\" ),\n",
                                        oa[0].c_str(), oa[1].c_str(), oa[2].c_str());
        }
        script += "    ],\n";
    }
    script += "}\n";
    script += "classes = [atom_class.get(data.atomType[atom], \"\") for atom in data.atoms]\n";
    script += "for index in reversed(range(sys.getNumForces())):\n";
    script += "    old = sys.getForce(index)\n";
    script += "    if not isinstance(old, openmm.CustomAngleForce):\n";
    script += "        continue\n";
    script += "    energy = old.getEnergyFunction()\n";
    script += "    if not \"distance(\" in energy:\n";
    script += "        continue\n";
    script += "    new = openmm.CustomCompoundBondForce(3, energy)\n";
    script += "    new.setName(old.getName())\n";
    script += "    for i in range(old.getNumGlobalParameters()):\n";
    script += "        name = old.getGlobalParameterName(i)\n";
    script += "        new.addGlobalParameter(name, old.getGlobalParameterDefaultValue(i))\n";
    script += "        # The force gets the name of its potential\n";
    script += "        if name.startswith(\"pot-\"):\n";
    script += "            new.setName(name[4:])\n";
    script += "    for i in range(old.getNumPerAngleParameters()):\n";
    script += "        new.addPerBondParameter(old.getPerAngleParameterName(i))\n";
    script += "    order = ordered.get(new.getName(), [])\n";
    script += "    for i in range(old.getNumAngles()):\n";
    script += "        p1, p2, p3, params = old.getAngleParameters(i)\n";
    script += "        if ( classes[p3], classes[p2], classes[p1] ) in order:\n";
    script += "            p1, p3 = p3, p1\n";
    script += "        new.addBond([ p1, p2, p3 ], params)\n";
    script += "    new.setForceGroup(old.getForceGroup())\n";
    script += "    new.setUsesPeriodicBoundaryConditions(old.usesPeriodicBoundaryConditions())\n";
    script += "    sys.removeForce(index)\n";
    script += "    if new.getNumBonds() > 0:\n";
    script += "        sys.addForce(new)\n";
    add_xml_child_val(parent, exml_names(xmlEntryOpenMM::SCRIPT), script.c_str());
}

void OpenMMWriter::removeEmptyImpropers(const ForceField *pd)
{
    for (auto node = xmlMap_.begin(); node != xmlMap_.end(); )
    {
        bool remove = (pd->interactionPresent(node->first) &&
                       Potential::HARMONIC_DIHEDRALS == pd->findForcesConst(node->first).potential());
        for (auto child = node->second->children; child && remove; child = child->next)
        {
            remove = !(XML_ELEMENT_NODE == child->type &&
                       xmlStrEqual(child->name, BAD_CAST exml_names(xmlEntryOpenMM::IMPROPER)));
        }
        if (remove)
        {
            xmlUnlinkNode(node->second);
            xmlFreeNode(node->second);
            node = xmlMap_.erase(node);
        }
        else
        {
            ++node;
        }
    }
}

/*! \brief Whether the parameters of Lennard-Jones are combined as the
 * NonbondedForce of OpenMM does, which has no other rules
 * \param[in] fs The Van der Waals interactions
 * \return true for an arithmetic sigma and a geometric epsilon
 */
static bool openMMCombinationRules(const ForceFieldParameterList &fs)
{
    const auto  pnames  = potentialToParameterName(Potential::LJ12_6);
    const auto &rules   = fs.combinationRules();
    const auto  sigma   = rules.find(pnames[lj12_6SIGMA]);
    const auto  epsilon = rules.find(pnames[lj12_6EPSILON]);
    return (rules.end() != sigma   && CombRule::Arithmetic == sigma->second.rule() &&
            rules.end() != epsilon && CombRule::Geometric  == epsilon->second.rule());
}

//! \brief Add global parameter
static void add_global(xmlNodePtr ptr,
                       const std::string &name,
                       int value)
{
    auto gp = add_xml_child(ptr, exml_names(xmlEntryOpenMM::GLOBALPARAMETER));
    add_xml_char(gp, exml_names(xmlEntryOpenMM::NAME), name.c_str());
    add_xml_int(gp, exml_names(xmlEntryOpenMM::DEFAULTVALUE), value);
}

/*! \brief The energy expression of a potential for OpenMM
 * \param[in] p The potential
 * \return the expression followed by the definitions of the names in it
 * that are not parameters, if there are any. Without those OpenMM stops
 * on the names it does not know.
 */
static std::string energyExpression(Potential p)
{
    auto        energy    = potentialToEnergy(p);
    const auto &prefactor = potentialToPreFactor(p);
    if (!prefactor.empty())
    {
        energy += "; " + prefactor;
    }
    return energy;
}

//! The per particle parameter for the kind of particle, see CombinationNames
static const char *particleKind = "vsite";

/*! \brief The energy expression of a nonbonded potential of pairs of
 * particles for OpenMM, with its combination rules
 *
 * The expression of the potential is in terms of the parameters of a
 * pair. A definition in an expression of OpenMM can use the names that
 * are defined after it, hence the combination rules, which give the
 * parameters of the pair from those of the two particles, come last.
 * \param[in] fs The interaction, with its potential and combination rules
 * \return the expression
 * \throws gmx::InvalidInputError if a parameter has no combination rule
 */
static std::string pairEnergyExpression(const ForceFieldParameterList &fs)
{
    const auto pnames  = potentialToParameterName(fs.potential());
    const bool hasKind = std::any_of(pnames.begin(), pnames.end(),
                                     [](const char *pname) { return 0 == std::strcmp(pname, particleKind); });
    return energyExpression(fs.potential()) + "; " +
        combinationRuleExpressions(fs.potential(), fs.combinationRules(), hasKind ? particleKind : "");
}

//! \brief Add potential entry
static void add_potential(xmlNodePtr       parent,
                          const Potential &p)
{
    // Prepend the name with pot_ to indicate what kind of parameter this is
    add_global(parent, "pot-" + potentialToString(p), 1);
}

void OpenMMWriter::addXmlSpecial(xmlNodePtr                       parent,
                                 const ForceField                *pd,
                                 const std::map<std::string, int> &ffTypeMap)
{
    const auto itIC = InteractionType::INDUCTIONCORRECTION;
    const auto itVC = InteractionType::VDWCORRECTION;
    std::map<InteractionType, std::string> allIT = 
        {
            { itIC, "induccorrtype" },
            { itVC, "vdwcorrtype" }
        };

    for(auto &it : allIT)
    {
        auto itype = it.first;
        if (!pd->interactionPresent(itype))
        {
            continue;
        }
        const auto &fs      = pd->findForcesConst(itype);
        if (fs.parametersConst().empty())
        {
            continue;
        }
        auto specPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMNONBONDEDFORCE));
        add_potential(specPtr, fs.potential());
        const std::string nnn("nexcl");
        if (fs.optionExists(nnn))
        {
            setNexcl(std::stoi(fs.optionValue(nnn)));
        }
        add_global(specPtr, "nexcl", nexcl());
        // Bondcutoff should be the same for all NonBonded and CustomNobonded forces
        // even though  we determine exclusions ourselves in the Python interface.
        add_xml_int(specPtr, "bondCutoff", nexcl());
        // The whole expression, with the combination rules of the force
        // field, since OpenMM uses this force as it is written here.
        add_xml_char(specPtr, "energy", pairEnergyExpression(fs).c_str());
        auto pname = potentialToParameterName(fs.potential());
        if (itype == itVC || itype == itIC)
        {
            for(size_t i = 0; i < pname.size(); i++)
            {
                auto specParam = add_xml_child(specPtr, exml_names(xmlEntryOpenMM::PERPARTICLEPARAMETER));
                add_xml_char(specParam, exml_names(xmlEntryOpenMM::NAME), pname[i]);
            }
        }
        else
        {
            gmx_fatal(FARGS, "Please implement support for potential %s in interaction %s",
                      potentialToString(fs.potential()).c_str(),
                      interactionTypeToString(itIC).c_str());
        }
        size_t count = 0;
        for(const auto &fft: ffTypeMap)
        {
            auto aType = pd->findParticleType(fft.first);
            for(int ii = 1; ii <= fft.second; ii++)
            {
                const std::string mytype(it.second);
                if (!aType->hasOption(mytype))
                {
                    fprintf(stderr, "Incomplete force field. No option %s for %s.\n",
                            mytype.c_str(), fft.first.c_str());
                    continue;
                }
                const auto myId  = Identifier(aType->optionValue(mytype));
                std::string type1 = fft.first;
                if (addNumbersToAtomTypes_)
                {
                    type1 = nameIndex(myId.id(), ii);
                }
                if (!fs.parameterExists(myId))
                {
                    fprintf(stderr, "No %s parameters for %s\n", interactionTypeToString(itype).c_str(),
                            myId.id().c_str());
                    continue;
                }
                auto param      = fs.findParameterMapConst(Identifier(myId));
                if (minTrain(param) >= ntrain_)
                {
                    auto nbParamPtr = add_xml_child(specPtr, exml_names(xmlEntryOpenMM::ATOM_RES));
                    add_xml_char(nbParamPtr, exml_names(xmlEntryOpenMM::TYPE_RES), type1.c_str());
                    auto pname = potentialToParameterName(fs.potential());
                    for(size_t j = 0; j < pname.size(); j++)
                    {
                        if (0 == std::strcmp(particleKind, pname[j]))
                        {
                            // The kind of particle, for the combination
                            // rule that depends on it (Kronecker), see
                            // CombinationNames
                            // The site of the second charge of an atom
                            // is part of that atom in ACT, and has no
                            // interaction of its own.
                            int kind = 0;
                            if (aType->apType() == ActParticle::Shell || aType->secondChargeSite())
                            {
                                kind = 2;
                            }
                            else if (aType->apType() == ActParticle::Vsite)
                            {
                                kind = 1;
                            }
                            add_xml_int(nbParamPtr, particleKind, kind);
                        }
                        else if (param.count(pname[j]) > 0 &&
                                 Mutability::Dependent != param[pname[j]].mutability())
                        {
                            add_xml_double(nbParamPtr, pname[j], param[pname[j]].internalValue());
                        }
                    }
                    count += 1;
                }
            }
        }
        if (count == 0)
        {
            xmlUnlinkNode(specPtr);
            xmlFreeNode(specPtr);
        }
    }
}
  
void OpenMMWriter::setChargeRow(MsgHandler        *msghandler,
                                const std::string &openMMtype,
                                int                row)
{
    const auto known = chargeRow_.insert({ openMMtype, row });
    if (!known.second && known.first->second != row)
    {
        msghandler->msg(ACTStatus::Error,
                        gmx::formatString("The particles of OpenMM type %s have charges of rows %d and %d, which OpenMM cannot distinguish.",
                                          openMMtype.c_str(), known.first->second, row));
    }
}

void OpenMMWriter::addXmlNonbonded(MsgHandler                      *msghandler,
                                   xmlNodePtr                       parent,
                                   const ForceField                *pd,
                                   const std::map<std::string, int> &ffTypeMap)
{
    // Fetch number of exclusions. 3 is the default in OpenMM.
    const auto &fs     = pd->findForcesConst(InteractionType::VDW);
    if (pd->nexcl() >= 0)
    {
        setNexcl(pd->nexcl());
    }
    // Now for Coulomb.
    auto coulombPotential = pd->potential(InteractionType::ELECTROSTATICS);

    xmlNodePtr customNBPtr = nullptr;
    xmlNodePtr coulombPtr  = nullptr;
    const bool pointCharge = (coulombPotential == Potential::COULOMB_POINT);
    // The NonbondedForce of OpenMM alone will do for Lennard-Jones and point
    // charges with its own combination rules. For all else a custom
    // non-bonded force is needed, also for Lennard-Jones with other
    // combination rules, see
    // https://github.com/AlexandriaChemistry/ACT/issues/714
    if (fs.potential() == Potential::LJ12_6 && coulombPotential == Potential::COULOMB_POINT &&
        openMMCombinationRules(fs))
    {
        msghandler->msg(ACTStatus::Debug, "Lennard-Jones and point charges with the combination rules of OpenMM: using its NonbondedForce.");
    }
    else
    {
        // Van der Waals: the expression of the potential with the
        // definitions it needs and the combination rules of the force
        // field.
        customNBPtr  = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMNONBONDEDFORCE));
        add_xml_char(customNBPtr, "energy", pairEnergyExpression(fs).c_str());
        // Bondcutoff should be zero for CustomNobondedForce since we determine exclusions
        // ourselves in the Python interface.
        add_xml_int(customNBPtr, "bondCutoff", 0);

        add_potential(customNBPtr, fs.potential());
        add_global(customNBPtr, "nexcl", nexcl());

        // This order is important!
        // Do not change the order of these parameters, otherwise the force field will not work
        for(const auto &pname : potentialToParameterName(fs.potential()))
        {
            auto grandchild2 = add_xml_child(customNBPtr, exml_names(xmlEntryOpenMM::PERPARTICLEPARAMETER));
            add_xml_char(grandchild2, exml_names(xmlEntryOpenMM::NAME), pname);
        }

        // Electrostatics: a force of its own, with the screening of the
        // charge distributions. The python interface sets the two global
        // parameters for the cut-off or particle mesh Ewald, see the
        // expression in potential.cpp.
        coulombPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMNONBONDEDFORCE));
        add_xml_char(coulombPtr, "energy", energyExpression(coulombPotential).c_str());
        add_xml_int(coulombPtr, "bondCutoff", 0);
        add_potential(coulombPtr, coulombPotential);
        add_global(coulombPtr, "nexcl", nexcl());
        add_global(coulombPtr, "act_ewald_alpha", 0);
        add_global(coulombPtr, "act_rf_shift", 0);
        auto uafr = add_xml_child(coulombPtr, exml_names(xmlEntryOpenMM::USEATTRIBUTEFROMRESIDUE));
        add_xml_char(uafr, exml_names(xmlEntryOpenMM::NAME), "charge");
        auto grandchild5 = add_xml_child(coulombPtr, exml_names(xmlEntryOpenMM::PERPARTICLEPARAMETER));
        add_xml_char(grandchild5, exml_names(xmlEntryOpenMM::NAME), "charge");
        if (!pointCharge)
        {
            auto grandchild6 = add_xml_child(coulombPtr, exml_names(xmlEntryOpenMM::PERPARTICLEPARAMETER));
            add_xml_char(grandchild6, exml_names(xmlEntryOpenMM::NAME), "zeta");
        }
    }
    
    // The NonbondedForce of OpenMM is always there. Without custom forces
    // it computes Lennard-Jones and point charges. With custom forces it
    // computes the reciprocal space part of PME, with point charges, and
    // of LJPME only.
    auto ljPtr        = add_xml_child(parent, exml_names(xmlEntryOpenMM::NONBONDEDFORCE));
    add_xml_double(ljPtr, "coulomb14scale", 1.0); 
    add_xml_double(ljPtr, "lj14scale", 1.0); 

    auto uafr = add_xml_child(ljPtr, exml_names(xmlEntryOpenMM::USEATTRIBUTEFROMRESIDUE));
    add_xml_char(uafr, exml_names(xmlEntryOpenMM::NAME), "charge");
    
    // Add custom and/or regular nonbonded parameters.
    for(const auto &fft: ffTypeMap)
    {
        auto aType = pd->findParticleType(fft.first);
        for(int i = 1; i <= fft.second; i++)
        {
            const std::string vdwtype("vdwtype");
            if (!aType->hasOption(vdwtype))
            {
                gmx_fatal(FARGS, "Incorrect force field. No option %s for %s.\n",
                          vdwtype.c_str(), fft.first.c_str());
            }
            const auto vdwId = Identifier(aType->optionValue(vdwtype));
            auto param = fs.findParameterMapConst(Identifier(vdwId));
            if (minTrain(param) < ntrain_)
            {
                continue;
            }
            std::string type1 = fft.first;
            if (addNumbersToAtomTypes_)
            {
                type1 = nameIndex(type1, i);
            }
            xmlNodePtr nbParamPtr = nullptr;
            if (nullptr == customNBPtr)
            {
                nbParamPtr = add_xml_child(ljPtr, exml_names(xmlEntryOpenMM::ATOM_RES));
            }
            else
            {
                nbParamPtr = add_xml_child(customNBPtr, exml_names(xmlEntryOpenMM::ATOM_RES));
            }
            add_xml_char(nbParamPtr, exml_names(xmlEntryOpenMM::TYPE_RES), type1.c_str());  
            
            // The parameters of the potential, for the custom force or,
            // for Lennard-Jones, for the NonbondedForce of OpenMM
            switch (fs.potential())
            {
            case Potential::WANG_BUCKINGHAM:
            case Potential::GENERALIZED_BUCKINGHAM:
            case Potential::BUCKINGHAM:
            case Potential::LJ14_7:
            case Potential::LJ8_6:
            case Potential::LJ12_6:
            case Potential::LJ12_6_4:
            case Potential::TT2b:
            case Potential::SLATER_ISA_TT:
                break;
            default:
                gmx_fatal(FARGS, "The Van der Waals potential %s is not supported for OpenMM\n",
                          potentialToString(fs.potential()).c_str());
            }
            auto pnames = potentialToParameterName(fs.potential());
            for(size_t j = 0; j < param.size(); j++)
            {
                if (Mutability::Dependent != param[pnames[j]].mutability())
                {
                    add_xml_double(nbParamPtr, pnames[j], param[pnames[j]].internalValue());
                }
            }
            if (nullptr != customNBPtr)
            {
                // The electrostatics needs each particle type, with the
                // width of its charge distribution, zero for a point charge
                auto qParamPtr = add_xml_child(coulombPtr, exml_names(xmlEntryOpenMM::ATOM_RES));
                add_xml_char(qParamPtr, exml_names(xmlEntryOpenMM::TYPE_RES), type1.c_str());
                if (!pointCharge)
                {
                    double zeta = aType->hasParameter(zetaName) ? aType->zeta() : 0.0;
                    if (Potential::COULOMB_SLATER == coulombPotential)
                    {
                        // As Coulomb_SS: a charge of row zero is a point
                        // charge, whatever its width. OpenMM has an
                        // expression for the first row only, see
                        // slaterScreening in potential.cpp.
                        const auto known = chargeRow_.find(type1);
                        const int  row   = chargeRow_.end() != known ? known->second : aType->row();
                        if (row > 1)
                        {
                            msghandler->msg(ACTStatus::Error,
                                            gmx::formatString("Slater charges of row %d are not supported for OpenMM, only those of the first row and point charges (row 0): particle type %s. A shell has the row of its atom.",
                                                              row, fft.first.c_str()));
                        }
                        else if (row == 0)
                        {
                            zeta = 0;
                        }
                    }
                    add_xml_double(qParamPtr, "zeta", zeta);
                }
                // The NonbondedForce needs Lennard-Jones parameters for
                // each particle type, but its direct space part is not
                // used with custom forces, hence no Lennard-Jones here.
                // With LJPME the reciprocal space part needs a dispersion
                // coefficient for each particle. That depends on the
                // cut-off for most potentials, and the python interface
                // derives it from the energy expression of the Van der
                // Waals force when a simulation starts, see
                // https://github.com/AlexandriaChemistry/ACT/issues/1717
                {
                    auto ljchild = add_xml_child(ljPtr, exml_names(xmlEntryOpenMM::ATOM_RES));
                    add_xml_char(ljchild, exml_names(xmlEntryOpenMM::TYPE_RES), type1.c_str());
                    add_xml_double(ljchild, "sigma", 1.0);
                    add_xml_double(ljchild, "epsilon", 0.0);
                }
            }
        }  
    }    
}

void OpenMMWriter::addXmlPolarization(xmlNodePtr                         parent,
                                      const ForceField                  *pd,
                                      const std::vector<DrudeParticle>  &particles,
                                      double                             epsr_fac)
{
    if (!pd->polarizable())
    {
        return;
    }
    // !!! Shell particle has to be type1, core particle has to be type2 !!!
    // OpenMM finds the parent of a shell from its type, hence each shell
    // type has one parent type, see addXmlForceField.
    const auto &fs             = pd->findForcesConst(InteractionType::POLARIZATION);
    auto pol_name       = potentialToParameterName(fs.potential());
    auto polPtr         = add_xml_child(parent, exml_names(xmlEntryOpenMM::DRUDEFORCE));
    std::vector<t_hyper_stuff> stuff;
    for(const auto &dp : particles)
    {
        auto aType = pd->findParticleType(dp.parentType);
        if (!aType->hasOption("poltype"))
        {
            continue;
        }
        const std::string poltype = aType->optionValue("poltype");
        auto param          = fs.findParameterMapConst(Identifier(poltype));
        if (minTrain(param) >= ntrain_)
        {
            const auto idType1 = Identifier({poltype});
            const auto alpha   = fs.findParameterTypeConst(idType1, pol_name[polALPHA]);
            // Now check for hyper polarizability, which force fields may leave out
            double fchyper = 0, rhyper = 0;
            if (param.count(pol_name[polFCHYPER]) > 0 && param.count(pol_name[polRHYPER]) > 0)
            {
                fchyper = param.find(pol_name[polFCHYPER])->second.value();
                rhyper  = param.find(pol_name[polRHYPER])->second.value();
            }
            auto shelltp = pd->findParticleType(poltype);

            const std::string &type1 = dp.shellOpenMMType;
            const std::string &type2 = dp.parentOpenMMType;
            auto grandchild2 = add_xml_child(polPtr, exml_names(xmlEntryOpenMM::PARTICLE));
            add_xml_char(grandchild2, exml_names(xmlEntryOpenMM::TYPE1), type1.c_str());
            add_xml_char(grandchild2, exml_names(xmlEntryOpenMM::TYPE2), type2.c_str());
            add_xml_double(grandchild2, "polarizability", alpha.internalValue());
            add_xml_double(grandchild2, exml_names(xmlEntryOpenMM::CHARGE_RES), shelltp->charge()*epsr_fac);
            add_xml_double(grandchild2, "thole", 0);
            if (fchyper > 0)
            {
                // Now add a pair
                stuff.push_back( { type1, type2, fchyper, rhyper } );
            }
        }
    }
    if (!stuff.empty())
    {
        addXmlHyper(parent, stuff);
    }
}

//! \return true if this is a non-bonded interaction
static bool isNB(InteractionType itype)
{
    std::set<InteractionType> NB = { InteractionType::ELECTROSTATICS,
                                     InteractionType::POLARIZATION,
                                     InteractionType::VDW,
                                     InteractionType::VDWCORRECTION,
                                     InteractionType::INDUCTIONCORRECTION };
    return (NB.find(itype) != NB.end());
}

void OpenMMWriter::makeXmlMap(xmlNodePtr        parent,
                              const ForceField *pd)
{
    for(const auto &fs: pd->forcesConst())
    {
        // Only bonded forces here.
        if (isNB(fs.first))
        {
            continue;
        }
        xmlNodePtr fsPtr = nullptr;
        const auto energy = potentialToEnergy(fs.second.potential());
        auto pname  = potentialToParameterName(fs.second.potential());
        switch (fs.second.potential())
        {
        case Potential::HARMONIC_BONDS:
            {
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::HARMONICBONDFORCE));
            }
            break;
        case Potential::MORSE_BONDS:
            {
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMBONDFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                add_global(fsPtr, "pot-MORSE-BONDS", 1);
                // Specify the per bond parameters
                for(int i = 0; i < morseNR; i++)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERBONDPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pname[i]);
                }
            }
            break;
        case Potential::HUA_BONDS:
            {
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMBONDFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                add_global(fsPtr, "pot-HUA-BONDS", 1);
                // Specify the per bond parameters
                for(int i = 0; i < huaNR; i++)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERBONDPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pname[i]);
                }
            }
            break;
        case Potential::CUBIC_BONDS:
            {
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMBONDFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                add_global(fsPtr, "pot-CUBIC-BONDS", 1);
                // Specify the per bond parameters
                for(int i = 0; i < cubicNR; i++)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERBONDPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pname[i]);
                }
            }
            break;
        case Potential::QUARTIC_BONDS:
            {
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMBONDFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                add_global(fsPtr, "pot-QUARTIC-BONDS", 1);
                // Specify the per bond parameters
                for(int i = 0; i < qbNR; i++)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERBONDPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pname[i]);
                }
            }
            break;
        case Potential::HARMONIC_ANGLES:
            fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::HARMONICANGLEFORCE));
            add_xml_double(fsPtr, "energy", 0);
            break;
        case Potential::QUARTIC_ANGLES:
            {
                // The angle theta of OpenMM is in radians, as the parameters
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMANGLEFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                for(int i = 0; i < qaNR; i++)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERANGLEPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pname[i]);
                }
            }
            break;
        case Potential::LINEAR_ANGLES:
        case Potential::UREY_BRADLEY_ANGLES:
        case Potential::CROSS_BOND_ANGLES:
            {
                // The energy expression with the parameters of each angle,
                // see addXmlAngleScript.
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMANGLEFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                add_potential(fsPtr, fs.second.potential());
                for (const auto &pn : pname)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERANGLEPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pn);
                }
            }
            break;
        case Potential::FOURIER_DIHEDRALS:
            fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::RBTORSIONFORCE));
            add_xml_double(fsPtr, "energy", 0);
            break;
        case Potential::PROPER_DIHEDRALS:
            fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::PERIODICTORSIONFORCE));
            add_xml_double(fsPtr, "energy", 0);
            break;
        case Potential::HARMONIC_DIHEDRALS:
            {
                // OpenMM has no harmonic dihedral, hence the energy
                // expression. With the ordering of CHARMM the atoms of
                // an improper dihedral are in the order of the classes,
                // the central atom first, as in ACT.
                fsPtr = add_xml_child(parent, exml_names(xmlEntryOpenMM::CUSTOMTORSIONFORCE));
                add_xml_char(fsPtr, "energy", energy.c_str());
                add_xml_char(fsPtr, "ordering", "charmm");
                for (const auto &pn : pname)
                {
                    auto grandchild0 = add_xml_child(fsPtr, exml_names(xmlEntryOpenMM::PERTORSIONPARAMETER));
                    add_xml_char(grandchild0, exml_names(xmlEntryOpenMM::NAME), pn);
                }
            }
            break;
        default:
            // Do nothing
            break;
        }
        if (fsPtr)
        {
            xmlMap_.insert({fs.first, fsPtr});
        }
    }
}

void OpenMMWriter::addTopologyEntries(MsgHandler                                        *msghandler,
                                      const ForceField                                  *pd,
                                      std::map<InteractionType, std::set<std::string> > *BondClassUsed,
                                      const Topology                                    *topology,
                                      const std::string                                 &molname)
{
    for (auto &fs : pd->forcesConst())
    {
        if (!topology->hasEntry(fs.first))
        {
            continue;
        }
        // Only bonded forces here.
        if (isNB(fs.first))
        {
            continue;
        }
        const auto pname = potentialToParameterName(fs.second.potential());
        if (BondClassUsed->end() == BondClassUsed->find(fs.first))
        {
            // Add empty set
            BondClassUsed->insert({fs.first, {}});
        }
        auto &ClassUsed = BondClassUsed->find(fs.first)->second;
        
        for(auto &entry : topology->entry(fs.first))
        {
            if (entry->id().atoms().empty())
            {
                msghandler->msg(ACTStatus::Debug, gmx::formatString("Skipping interaction %s",
                                                                    interactionTypeToString(fs.first).c_str()));
                continue;
            }
            const auto &bondId = entry->id().id();
            const auto &atoms  = entry->id().atoms();
            if (ClassUsed.end() == ClassUsed.find(bondId))
            {
                ClassUsed.insert(bondId);
                switch(fs.second.potential())
                {
                case Potential::HARMONIC_BONDS:
                    {
                        const std::vector<const char *> omm_bonds = { "k", "length", nullptr };
                        addXmlBond(xmlMap_[fs.first], xmlEntryOpenMM::BOND_RES,
                                   atoms, omm_bonds, entry->params());
                        if (entry->params()[bondENERGY] != 0)
                        {
                            // The HarmonicBondForce of OpenMM, which is
                            // needed for constraints, has no constant,
                            // hence a second force for the constants.
                            if (nullptr == bondEnergyPtr_)
                            {
                                bondEnergyPtr_ = xmlNewNode(nullptr, BAD_CAST exml_names(xmlEntryOpenMM::CUSTOMBONDFORCE));
                                xmlAddNextSibling(xmlMap_[fs.first], bondEnergyPtr_);
                                add_xml_char(bondEnergyPtr_, "energy", pname[bondENERGY]);
                                add_global(bondEnergyPtr_, "pot-HARMONIC_BONDS_ENERGY", 1);
                                auto perBond = add_xml_child(bondEnergyPtr_, exml_names(xmlEntryOpenMM::PERBONDPARAMETER));
                                add_xml_char(perBond, exml_names(xmlEntryOpenMM::NAME), pname[bondENERGY]);
                            }
                            const std::vector<const char *> omm_energy = { nullptr, nullptr, pname[bondENERGY] };
                            addXmlBond(bondEnergyPtr_, xmlEntryOpenMM::BOND_RES,
                                       atoms, omm_energy, entry->params());
                        }
                    }
                    break;
                case Potential::CUBIC_BONDS:
                case Potential::MORSE_BONDS:
                case Potential::HUA_BONDS:
                case Potential::QUARTIC_BONDS:
                    addXmlBond(xmlMap_[fs.first], xmlEntryOpenMM::BOND_RES,
                               atoms, pname, entry->params());
                    break;
                case Potential::HARMONIC_ANGLES:
                    {
                        const std::vector<const char *> omm_angles = { "k", "angle" };
                        addXmlBond(xmlMap_[fs.first], xmlEntryOpenMM::ANGLE_CLASS,
                                   atoms, omm_angles, entry->params());
                    }
                    break;
                case Potential::UREY_BRADLEY_ANGLES:
                case Potential::LINEAR_ANGLES:
                case Potential::CROSS_BOND_ANGLES:
                case Potential::QUARTIC_ANGLES:
                    addXmlBond(xmlMap_[fs.first], xmlEntryOpenMM::ANGLE_CLASS,
                               atoms, pname, entry->params());
                    if ((Potential::LINEAR_ANGLES == fs.second.potential() ||
                         Potential::CROSS_BOND_ANGLES == fs.second.potential()) &&
                        atoms.front() != atoms.back())
                    {
                        // The parameters belong to the atoms in this order,
                        // which matters if the energy is not the same when
                        // the outer atoms are swapped.
                        orderedAngles_[fs.second.potential()].insert(atoms);
                    }
                    break;
                case Potential::FOURIER_DIHEDRALS:
                    addXmlBond(xmlMap_[fs.first], xmlEntryOpenMM::PROPER,
                               atoms, pname, entry->params());
                    break;
                case Potential::PROPER_DIHEDRALS:
                    {
                        // The PeriodicTorsionForce of OpenMM is
                        // k1*(1+cos(periodicity1*theta-phase1)), with a
                        // whole number for the periodicity.
                        const auto &params = entry->params();
                        const long  mult   = std::lround(params[pdihMULT]);
                        if (std::abs(params[pdihMULT] - mult) > 1e-6)
                        {
                            msghandler->msg(ACTStatus::Error,
                                            gmx::formatString("OpenMM needs a whole number for the multiplicity of dihedral %s, not %g.",
                                                              bondId.c_str(), params[pdihMULT]));
                        }
                        auto proper = add_xml_child(xmlMap_[fs.first], exml_names(xmlEntryOpenMM::PROPER));
                        addBondAtoms(proper, atoms);
                        add_xml_int(proper, "periodicity1", static_cast<int>(mult));
                        add_xml_double(proper, "phase1", params[pdihANGLE]);
                        add_xml_double(proper, "k1", params[pdihKP]);
                    }
                    break;
                case Potential::HARMONIC_DIHEDRALS:
                    {
                        // The classes in the order of the atoms of the
                        // improper dihedral, the central atom first, as
                        // OpenMM wants it. That is the order in which the
                        // dihedral angle is computed in ACT. The identifier
                        // can have the central atom last, or the other
                        // atoms in another order, depending on how the
                        // force field allows them to be swapped.
                        const std::string        btype("bondtype");
                        std::vector<std::string> classes;
                        for (const auto ai : entry->atomIndices())
                        {
                            const auto &ffType = topology->atoms()[ai].ffType();
                            const auto  aType  = pd->findParticleType(ffType);
                            classes.push_back(aType->hasOption(btype) ? aType->optionValue(btype) : ffType);
                        }
                        addXmlBond(xmlMap_[fs.first], xmlEntryOpenMM::IMPROPER,
                                   classes, pname, entry->params());
                    }
                    break;
                    
                case Potential::COULOMB_POINT:
                case Potential::COULOMB_GAUSSIAN:
                case Potential::COULOMB_SLATER:
                case Potential::LJ12_6:
                case Potential::LJ12_6_4:
                case Potential::LJ14_7:
                case Potential::LJ8_6:
                case Potential::WANG_BUCKINGHAM:
                case Potential::GENERALIZED_BUCKINGHAM:
                case Potential::TANG_TOENNIES:
                case Potential::TT2b:
                case Potential::SLATER_ISA_TT:
                case Potential::BORN_MAYER:
                case Potential::MACDANIEL_SCHMIDT:
                case Potential::POLARIZATION:
                case Potential::VSITE3OUTS:
                case Potential::VSITE3OUT:
                case Potential::VSITE3S:
                case Potential::VSITE3FD:
                case Potential::VSITE3FAD:
                case Potential::VSITE3:
                case Potential::VSITE2:
                case Potential::VSITE2FD:
                case Potential::VSITE1:
                case Potential::VSITE4:
                case Potential::VSITE4S:
                case Potential::VSITE4S3:
                    break;
                default:
                    {
                        // The potential of a virtual site has the name of its
                        // interaction type
                        auto       itype = interactionTypeToString(fs.first);
                        const auto pot   = potentialToString(fs.second.potential());
                        if (pot != itype)
                        {
                            itype += " with potential " + pot;
                        }
                        msghandler->msg(ACTStatus::Error,
                                        gmx::formatString("%s (%s) of %s cannot be written for OpenMM, since the interface of ACT does not support it. A force field without it is needed for OpenMM, while alexandria simulate can use this one. See the section on the ACT-OpenMM interface in the manual for what is supported.",
                                                          itype.c_str(), bondId.c_str(), molname.c_str()));
                    }
                }
            }
        }
    }
}

//! Add a value attribute to a parent
static void add_xml_weight(xmlNodePtr  parent,
                           const char *wname,
                           double      w)
{
    const auto w1 = gmx::formatString("%.8f", w);
    add_xml_char(parent, wname, w1.c_str());
}

/*! \brief The weights of a virtual site that is a local coordinate site in OpenMM
 *
 * OpenMM puts a local coordinate site at
 * origin + p1 x + p2 y + p3 z, where the origin is the sum of the
 * positions of the atoms with the weights wo, which add up to one, and
 * x, y and z are an orthonormal frame: x is the normalized sum of the
 * positions with the weights wx, z the normalized cross product of x and
 * the sum with the weights wy, and y = z x x. The weights wx and wy add
 * up to zero. A direction of length zero is left zero by OpenMM, hence
 * a site that only needs x can have zero weights wy. The sites of ACT
 * are those of VsiteHandler, with the atoms in the order of the entry:
 * - VSITE2FD: at the distance a from atom i along the bond to j,
 * - VSITE3FD: at the distance b from the central atom j along
 *   r_ji + a r_jk,
 * - VSITE3FAD: at the distance d from atom i, at the angle theta with
 *   the bond from i to j, in the plane of i, j and k, on the side of k,
 * - VSITE4, VSITE4S and VSITE4S3: linear combinations of the positions
 *   of four atoms, with the weights as origin and p = 0. The frame
 *   does not matter then.
 * \param[in]  itype   The type of virtual site
 * \param[in]  indices The atoms of the entry, the site last
 * \param[in]  params  The parameters of the site
 * \param[out] weights The weights wo, wx and wy of each atom
 * \param[out] local   The local position p
 * \return whether the site is a local coordinate site
 */
static bool localCoordinates(InteractionType                         itype,
                             const std::vector<int>                 &indices,
                             const std::vector<double>              &params,
                             std::map<int, std::array<double, 3>>   *weights,
                             std::array<double, 3>                  *local)
{
    weights->clear();
    *local = { 0, 0, 0 };
    switch (itype)
    {
    case InteractionType::VSITE2FD:
        *weights = { { indices[0], { 1, -1, 0 } },
                     { indices[1], { 0,  1, 0 } } };
        *local   = { params[vsite2fdA], 0, 0 };
        break;
    case InteractionType::VSITE3FD:
        {
            // The y axis, from i to k, only completes the frame
            double a = params[vsite3fdA];
            *weights = { { indices[0], { 0,  1,  -1 } },
                         { indices[1], { 1, -1-a, 0 } },
                         { indices[2], { 0,  a,   1 } } };
            *local   = { params[vsite3fdB], 0, 0 };
        }
        break;
    case InteractionType::VSITE3FAD:
        {
            // The part of r_jk perpendicular to r_ij is the y axis
            double theta = params[vsite3fadA];
            double d     = params[vsite3fadB];
            *weights = { { indices[0], { 1, -1,  0 } },
                         { indices[1], { 0,  1, -1 } },
                         { indices[2], { 0,  0,  1 } } };
            *local   = { d*std::cos(theta), d*std::sin(theta), 0 };
        }
        break;
    case InteractionType::VSITE4:
    case InteractionType::VSITE4S:
    case InteractionType::VSITE4S3:
        {
            // The weights of the atoms in the order of the entry
            std::array<double, 4> wo;
            if (InteractionType::VSITE4 == itype)
            {
                wo = { params[vsite4A], 1 - params[vsite4A] - params[vsite4B] - params[vsite4C],
                       params[vsite4B], params[vsite4C] };
            }
            else if (InteractionType::VSITE4S == itype)
            {
                wo = { params[vsite4sA], 1 - params[vsite4sA] - 2*params[vsite4sB],
                       params[vsite4sB], params[vsite4sB] };
            }
            else
            {
                // The central atom comes first
                double a = params[vsite4s3A];
                wo = { 1 - 3*a, a, a, a };
            }
            // Any frame will do, since the site is at its origin
            *weights = { { indices[0], { wo[0], -1, -1 } },
                         { indices[1], { wo[1],  1,  0 } },
                         { indices[2], { wo[2],  0,  1 } },
                         { indices[3], { wo[3],  0,  0 } } };
        }
        break;
    default:
        return false;
    }
    return true;
}

void OpenMMWriter::addXmlForceField(MsgHandler                *msghandler,
                                    xmlNodePtr                 parent,
                                    const ForceField          *pd,
                                    const std::vector<ACTMol> &actmols)
{
    // We have to make a list of atomtypes, and residue definitions at the same time.
    // Therefore we need to keep track of multiple branches in the xml tree at the same
    // time.
    // What this file is, for the program that reads it. OpenMM itself
    // does not use this.
    auto infoPtr = add_xml_child(parent, "Info");
    add_xml_child_val(infoPtr, "Source", "Alexandria Chemistry Toolkit");
    add_xml_child_val(infoPtr, "ActOpenMMFormat", gmx::formatString("%d", openMMFormat).c_str());
    auto xmlAtomTypePtr     = add_xml_child(parent, exml_names(xmlEntryOpenMM::ATOMTYPES));
    auto xmlResiduePtr      = add_xml_child(parent, exml_names(xmlEntryOpenMM::RESIDUES));
    makeXmlMap(parent, pd);
    // Compute epsilon r if relevant
    double epsr_fac = 1;
    {
        auto epsilonr = pd->epsilonr();
        if (epsilonr <= 0)
        {
            GMX_THROW(gmx::InvalidInputError(gmx::formatString("Incorrect epsilonr '%g'", epsilonr).c_str()));
        }
        epsr_fac = std::sqrt(1.0/epsilonr);
        if (epsilonr != 1)
        {
            printf("Scaling charges to accomodate for epsilonr = %g\n", epsilonr);
        }
    }

    // See comment below about fftypeLocalMap.
    std::map<std::string, int> fftypeGlobalMap;
    // The OpenMM type of the shells, for the OpenMM type of their parent and
    // their rank among its shells. OpenMM finds the parent of a shell from
    // the types in the DrudeForce, hence each shell type should have a single
    // parent type. Since different particle types can have the same shell
    // type in ACT, the shell types are numbered over all molecules.
    std::map<std::string, std::string> shellOpenMMType;
    // The number of OpenMM types of each shell type
    std::map<std::string, int>         shellTypeCount;
    // Without numbering, the force field type of the parent of each shell type
    std::map<std::string, std::string> shellParentType;
    // The shells and their parents for the DrudeForce
    std::vector<DrudeParticle>         drudeParticles;
    // List of compounds that we have encountered
    std::set<std::string> InchiUsed;
    // The bond types used.
    std::map<InteractionType, std::set<std::string> > BondClassUsed;
    // Loop over all molecules
    for(auto &actmol : actmols)
    {
        auto fragmentHandler  = actmol.fragmentHandler();
        if (!fragmentHandler)
        {
            printf("No complete information for %s, skipping conversion to OpenMM.\n", actmol.getMolname().c_str());
            continue;
        }
        auto fragIds           = fragmentHandler->ids();
        // First residue will be defined below.
        xmlNodePtr residuePtr  = nullptr;
        const auto &topologies = fragmentHandler->topologies();
        // The atoms that are part of the present residue
        const std::set<int>   AtomsInResidue;
        for(size_t fff = 0; fff < topologies.size(); fff++)
        {
            if (InchiUsed.find(fragIds[fff]) != InchiUsed.end())
            {
                continue;
            }
            // Time for a new residue, but prevent that we repeat them.
            // We have to rely on residue names to indicate identical chemical moieties,
            // that is if we for instance have an N-terminal amino acid, it should
            // be a different residue from a mid-chain amino acid.
            // This is taken care of under the hood when reading through the OpenBabel
            // interface, which replaces the residue names by InChi strings.
            auto myatoms       = topologies[fff].atoms();
                    
            // Check whether we have to terminate the residue by defining bonds
            residuePtr = add_xml_child(xmlResiduePtr, exml_names(xmlEntryOpenMM::RESIDUE));
            const auto resname = residueNames_.find(fragIds[fff]);
            if (residueNames_.end() == resname)
            {
                GMX_THROW(gmx::InternalError(gmx::formatString("No residue name for %s", fragIds[fff].c_str()).c_str()));
            }
            add_xml_char(residuePtr, exml_names(xmlEntryOpenMM::NAME), resname->second.c_str());
            InchiUsed.insert(fragIds[fff]);
            // If we need to add numbers to types to distinguish types within a compound,
            // then we need to store what we have used. The map is from force field type
            // to a number index. It restarts from 1 for every molecule, then if we add a
            // new copy of the same force field type we increase the number.
            std::map<std::string, int> fftypeLocalMap;
            // The atom names within the molecule, the same as in the PDB file
            auto inames = particleNames(myatoms);
            for (size_t i = 0; i < myatoms.size(); i++)
            {
                // Shells are treated with their parent below
                if (ActParticle::Shell == myatoms[i].pType())
                {
                    continue;
                }
                // First do atom type stuff
                const auto ffType            = myatoms[i].ffType();
                // Local index, default 1
                int localIndex         = 1;
                const auto ffLocalPtr        = fftypeLocalMap.find(ffType);
                if (fftypeLocalMap.end() != ffLocalPtr)
                {
                    // Increase localPtr if needed and store it in variable
                    if (addNumbersToAtomTypes_)
                    {
                        ffLocalPtr->second++;
                        localIndex = ffLocalPtr->second;
                    }
                }
                else
                {
                    fftypeLocalMap.insert({ffType, localIndex});
                }
                // Make OpenMM type
                std::string openMMtype = ffType;
                if (addNumbersToAtomTypes_)
                {
                    openMMtype += gmx::formatString("_%d", localIndex);
                    msghandler->writeDebug(gmx::formatString("Adding openMMtype %s counter %d", openMMtype.c_str(), localIndex));
                }
                // Now check whether this type is in the global map
                bool addGlobalAtomType = false;
                auto ffGlobalPtr = fftypeGlobalMap.find(ffType);
                if (fftypeGlobalMap.end() == ffGlobalPtr)
                {
                    // New global atomtype
                    fftypeGlobalMap.insert({ ffType, 1});
                    ffGlobalPtr = fftypeGlobalMap.find(ffType);

                    addGlobalAtomType = true;
                }
                else if (addNumbersToAtomTypes_ && localIndex > ffGlobalPtr->second)
                {
                    ffGlobalPtr->second = localIndex;
                    addGlobalAtomType = true;
                }
                if (addGlobalAtomType)
                {
                    auto aType = pd->findParticleType(ffType);
                    // Make OpenMM class, that does not need the numbering.
                    std::string openMMclass = ffType;
                    const std::string btype("bondtype");
                    if (aType->hasOption(btype))
                    {
                        openMMclass = aType->optionValue(btype);
                    }
                    auto newAtype = add_xml_child(xmlAtomTypePtr, exml_names(xmlEntryOpenMM::TYPE));
                    add_xml_char(newAtype, exml_names(xmlEntryOpenMM::NAME), openMMtype.c_str());
                    add_xml_char(newAtype, exml_names(xmlEntryOpenMM::CLASS), openMMclass.c_str());
                    addXmlElemMass(newAtype, pd, aType);
                    typeClass_[openMMtype] = openMMclass;
                }
                int reali = tellme_RealAtom(i, myatoms);
                setChargeRow(msghandler, openMMtype, myatoms[i].row());

                if (myatoms[i].pType() == ActParticle::Atom || myatoms[i].pType() == ActParticle::Vsite)
                {
                    auto baby = add_xml_child(residuePtr, exml_names(xmlEntryOpenMM::ATOM_RES));
                    const auto &iname = inames[i];
                    add_xml_char(baby, exml_names(xmlEntryOpenMM::NAME), iname.c_str());
                    
                    add_xml_char(baby, exml_names(xmlEntryOpenMM::TYPE_RES), openMMtype.c_str());
                    add_xml_double(baby, exml_names(xmlEntryOpenMM::CHARGE_RES), myatoms[i].charge()*epsr_fac);
                    
                    auto nshells  = myatoms[i].shells().size();
                    size_t ishell = 0;
                    for(const auto &shell: myatoms[i].shells())
                    {
                        auto baby      = add_xml_child(residuePtr, exml_names(xmlEntryOpenMM::ATOM_RES));
                        auto shellName = nameIndex(myatoms[shell].ffType(), reali);
                        std::string shellExt;
                        if (nshells > 1)
                        {
                            shellExt   = gmx::formatString("%c", static_cast<char>('a'+ishell));
                            shellName += shellExt;
                        }
                        // The same OpenMM type for all shells with the same
                        // OpenMM type of their parent
                        const auto shellFfType = myatoms[shell].ffType();
                        const auto key         = openMMtype + shellExt;
                        auto known       = shellOpenMMType.find(key);
                        if (shellOpenMMType.end() == known)
                        {
                            std::string shellType = shellFfType;
                            if (addNumbersToAtomTypes_)
                            {
                                shellTypeCount[shellFfType] += 1;
                                shellType = nameIndex(shellFfType, shellTypeCount[shellFfType]);
                                // The other forces need the number of shell types
                                fftypeGlobalMap[shellFfType] = shellTypeCount[shellFfType];
                            }
                            else
                            {
                                const auto pt = shellParentType.find(shellFfType);
                                if (shellParentType.end() != pt && pt->second != ffType)
                                {
                                    msghandler->msg(ACTStatus::Error,
                                                    gmx::formatString("Shell type %s belongs to particle types %s and %s, which OpenMM cannot distinguish without numbering the atom types, please use -numberAtypes.",
                                                                      shellFfType.c_str(), pt->second.c_str(), ffType.c_str()));
                                }
                                shellParentType.insert({ shellFfType, ffType });
                                fftypeGlobalMap.insert({ shellFfType, 1 });
                            }
                            known = shellOpenMMType.insert({ key, shellType }).first;
                            // Each OpenMM atom type is added once
                            bool newType = std::none_of(drudeParticles.begin(), drudeParticles.end(),
                                                        [&shellType](const DrudeParticle &dp)
                                                        { return dp.shellOpenMMType == shellType; });
                            if (newType)
                            {
                                auto shellAType = pd->findParticleType(shellFfType);
                                std::string openMMclass = shellFfType;
                                const std::string btype("bondtype");
                                if (shellAType->hasOption(btype))
                                {
                                    openMMclass = shellAType->optionValue(btype);
                                }
                                auto newAtype = add_xml_child(xmlAtomTypePtr, exml_names(xmlEntryOpenMM::TYPE));
                                add_xml_char(newAtype, exml_names(xmlEntryOpenMM::NAME), shellType.c_str());
                                add_xml_char(newAtype, exml_names(xmlEntryOpenMM::CLASS), openMMclass.c_str());
                                addXmlElemMass(newAtype, pd, shellAType);
                            }
                            drudeParticles.push_back({ ffType, openMMtype, shellType });
                        }
                        const auto &shellType = known->second;
                        setChargeRow(msghandler, shellType, myatoms[shell].row());
                        add_xml_char(baby, exml_names(xmlEntryOpenMM::NAME), shellName.c_str());
                        add_xml_char(baby, exml_names(xmlEntryOpenMM::TYPE_RES), shellType.c_str());
                        add_xml_double(baby, exml_names(xmlEntryOpenMM::CHARGE_RES), myatoms[shell].charge()*epsr_fac);
                        ishell += 1;
                    }
                    if (myatoms[i].pType() == ActParticle::Vsite)
                    {
                        auto baby = add_xml_child(residuePtr, exml_names(xmlEntryOpenMM::VSITE_RES));
                        // Could be different vsite types, remember to implement those.
                        std::map<InteractionType, const char *> itypes = { 
                            { InteractionType::VSITE1,     "average2"   },
                            { InteractionType::VSITE2,     "average2"   },
                            { InteractionType::VSITE3OUT,  "outOfPlane" },
                            { InteractionType::VSITE3OUTS, "outOfPlane" },
                            { InteractionType::VSITE3,     "average3"   },
                            { InteractionType::VSITE3S,    "average3"   },
                            { InteractionType::VSITE2FD,   "localCoords" },
                            { InteractionType::VSITE3FD,   "localCoords" },
                            { InteractionType::VSITE3FAD,  "localCoords" },
                            { InteractionType::VSITE4,     "localCoords" },
                            { InteractionType::VSITE4S,    "localCoords" },
                            { InteractionType::VSITE4S3,   "localCoords" }
                        };
                        for(const auto &itp : itypes)
                        {
                            if (!topologies[fff].hasEntry(itp.first))
                            {
                                continue;
                            }
                            for(const auto &ee : topologies[fff].entry(itp.first))
                            {
                                auto indices = ee->atomIndices();
                                // Check whether the present vsite is the last in the
                                // atom indices. Let's ignore multiple vsite constructors
                                // for the same vsite for now.
                                if (static_cast<int>(i) == indices[indices.size()-1])
                                {
                                    add_xml_char(baby, exml_names(xmlEntryOpenMM::TYPE_RES), itp.second);
                                    add_xml_char(baby, exml_names(xmlEntryOpenMM::SITENAME), iname.c_str());
                                    
                                    //! \todo get data from topology instead of making stuff up.
                                    std::vector<int> cores = myatoms[i].parents();
                                    if (itp.first ==  InteractionType::VSITE3OUTS ||
                                        itp.first ==  InteractionType::VSITE3OUT)
                                    {
                                        // We have to swap cores 0 and 1
                                        std::swap(cores[0], cores[1]);
                                    }
                                    if (itp.first ==  InteractionType::VSITE1)
                                    {
                                        // Add a second copy of the parent
                                        cores.push_back(cores[0]);
                                    }
                                    int ppp = 1;
                                    for(const auto &parent : cores)
                                    {
                                        const auto an = gmx::formatString("atomName%d", ppp);
                                        if (static_cast<size_t>(parent) < inames.size())
                                        {
                                            add_xml_char(baby, an, inames[parent].c_str());
                                            // Add an (artificial) bond such that OpenMM will generate
                                            // exclusions for this. See
                                            // https://github.com/openmm/openmm/issues/811
                                            // However do not add two bonds for a VSITE1 just because we need to
                                            // add the same atomName twice. Puh, nasty hacks.
                                            if (ppp == 1 || itp.first !=  InteractionType::VSITE1)
                                            {
                                                addXmlResidueBond(residuePtr,
                                                                  inames[i], inames[parent]);
                                            }
                                        }
                                        else
                                        {
                                            add_xml_char(baby, an, myatoms[parent].name().c_str());
                                        }
                                        ppp += 1;
                                    }
                                    switch (itp.first)
                                    {
                                    case InteractionType::VSITE1:
                                        {
                                            add_xml_weight(baby, "weight1", 1);
                                            add_xml_weight(baby, "weight2", 0);
                                        }
                                        break;
                                    case InteractionType::VSITE2:
                                        {
                                            auto p = ee->params()[0];
                                            add_xml_weight(baby, "weight1", 1-p);
                                            add_xml_weight(baby, "weight2", p);
                                        }
                                        break;
                                    case InteractionType::VSITE3S:
                                        {
                                            auto p = ee->params()[0];
                                            add_xml_weight(baby, "weight1", p);
                                            add_xml_weight(baby, "weight2", 1-2*p);
                                            add_xml_weight(baby, "weight3", p);
                                        }
                                        break;
                                    case InteractionType::VSITE3:
                                        {
                                            auto p = ee->params();
                                            add_xml_weight(baby, "weight1", p[0]);
                                            add_xml_weight(baby, "weight2", 1-p[0]-p[1]);
                                            add_xml_weight(baby, "weight3", p[1]);
                                        }
                                        break;
                                    case InteractionType::VSITE3OUT:
                                        {
                                            auto p = ee->params();
                                            add_xml_weight(baby, "weight12", p[0]);
                                            add_xml_weight(baby, "weight13", p[1]);
                                            // To make the two vsites different, we assume they are next to each other
                                            // in the row of atoms. In which order the vsites have +/- does not matter.
                                            int sign = 2*(i % 2)-1;
                                            add_xml_weight(baby, "weightCross", sign*p[2]);
                                        }
                                        break;
                                    case InteractionType::VSITE2FD:
                                    case InteractionType::VSITE3FD:
                                    case InteractionType::VSITE3FAD:
                                    case InteractionType::VSITE4:
                                    case InteractionType::VSITE4S:
                                    case InteractionType::VSITE4S3:
                                        {
                                            // A local coordinate site, see localCoordinates
                                            std::map<int, std::array<double, 3>> w;
                                            std::array<double, 3>                local;
                                            localCoordinates(itp.first, indices, ee->params(), &w, &local);
                                            int nw = 1;
                                            for (const auto &parent : cores)
                                            {
                                                const auto &wp = w[parent];
                                                add_xml_weight(baby, gmx::formatString("wo%d", nw).c_str(), wp[0]);
                                                add_xml_weight(baby, gmx::formatString("wx%d", nw).c_str(), wp[1]);
                                                add_xml_weight(baby, gmx::formatString("wy%d", nw).c_str(), wp[2]);
                                                nw += 1;
                                            }
                                            add_xml_weight(baby, "p1", local[0]);
                                            add_xml_weight(baby, "p2", local[1]);
                                            add_xml_weight(baby, "p3", local[2]);
                                        }
                                        break;
                                    case InteractionType::VSITE3OUTS:
                                        {
                                            auto p = ee->params();
                                            add_xml_weight(baby, "weight12", p[0]);
                                            add_xml_weight(baby, "weight13", p[0]);
                                            // See above
                                            int sign = 2*(i % 2)-1;
                                            add_xml_weight(baby, "weightCross", sign*p[1]);
                                        }
                                        break;
                                    default:
                                        msghandler->msg(ACTStatus::Warning,
                                                        gmx::formatString("InteractionType %s not supported yet.",
                                                                          interactionTypeToString(itp.first).c_str()));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            // Add bonds
            addXmlResidueBonds(residuePtr, pd, &topologies[fff]);
            // Add bond types.
            addTopologyEntries(msghandler, pd, &BondClassUsed, actmol.topology(), actmol.getMolname());
        }
    }
    // The angle forces are complete now
    addXmlAngleScript(parent, pd);
    removeEmptyImpropers(pd);
    if (msghandler->ok())
    {
        addXmlNonbonded(msghandler, parent, pd, fftypeGlobalMap);
    }
    if (msghandler->ok())
    {
        addXmlSpecial(parent, pd, fftypeGlobalMap);
        addXmlPolarization(parent, pd, drudeParticles, epsr_fac);
    }
}

void OpenMMWriter::writeXml(MsgHandler                *msghandler,
                            const std::string         &fileName,
                            const ForceField          *pd,
                            const std::vector<ACTMol> &actmols)
{
    xmlDocPtr   doc;
    xmlDtdPtr   dtd;
    xmlNodePtr  myroot;
    xmlChar    *libdtdname, *dtdname, *gmx;
    
    gmx        = (xmlChar *) "ForceField";
    dtdname    = (xmlChar *) "ForceField.dtd";
    libdtdname = dtdname;

    if ((doc = xmlNewDoc((xmlChar *)"1.0")) == nullptr)
    {
        gmx_fatal(FARGS, "Creating XML document %s", fileName.c_str());
    }

    if ((dtd = xmlCreateIntSubset(doc, dtdname, libdtdname, dtdname)) == nullptr)
    {
        gmx_fatal(FARGS, "Creating XML DTD in %s", fileName.c_str());
    }

    if ((myroot = xmlNewDocNode(doc, nullptr, gmx, nullptr)) == nullptr)
    {
        msghandler->msg(ACTStatus::Error,
                        gmx::formatString("Problem creating XML root element for file %s", fileName.c_str()));
    }
    if (msghandler->ok())
    {
        dtd->next    = myroot;
        myroot->prev = (xmlNodePtr) dtd;
        
        /* Add molecule definitions */
        addXmlForceField(msghandler, myroot, pd, actmols);
    }
    // Do not compress the OpenMM file.
    if (msghandler->ok())
    {
        xmlSetDocCompressMode(doc, 0);
        if (xmlSaveFormatFileEnc(fileName.c_str(), doc, "ISO-8859-1", 2) == 0)
        {
            msghandler->msg(ACTStatus::Error,
                            gmx::formatString("Problem saving file %s", fileName.c_str()));
        }
    }
    else
    {
        msghandler->msg(ACTStatus::Info, "Not writing OpenMM file because of errors");
    }
    xmlFreeDoc(doc);
}

/*! Residue names that OpenMM renames or makes bonds for, from its
 * pdbNames.xml and residues.xml up to OpenMM 8.6, which added SPC, T4P
 * and H2O for water. Other names of water models are added as well, since
 * later versions of OpenMM may treat them as water too.
 */
static const std::set<std::string> openMMResidues = {
    "A", "A3", "A5", "ACE", "ADE", "AIB", "ALA", "ALL", "ARG", "ASH", "ASN", "ASP",
    "C", "C3", "C5", "CYS", "CYT", "CYX", "DA", "DA3", "DA5", "DAD", "DC", "DC3",
    "DC5", "DCY", "DG", "DG3", "DG5", "DGU", "DI", "DT", "DT3", "DT5", "FOR", "G",
    "G3", "G5", "GLH", "GLN", "GLU", "GLY", "GUA", "H20", "H2O", "HID", "HIE", "HIH",
    "HIP", "HIS", "HOH", "HSD", "HSH", "HSP", "I", "ILE", "LEU", "LYS", "MET", "NH2",
    "NHE", "NMA", "NME", "NUCLEIC", "ORN", "PCA", "PHE", "PRO", "PROTEIN", "SER", "SOL",
    "SPC", "SPCE", "T3P", "T4P", "T5P", "THR", "THY", "TIP", "TIP3", "TIP4", "TIP5",
    "TP3", "TP4", "TP5", "TRP", "TYR", "U", "U3", "U5", "UNK", "URA", "VAL", "WAT"
};

//! \return whether name can be used as a residue name for OpenMM
static bool validResidueName(const std::string &name)
{
    if (name.empty() || name.size() > 4 ||
        !std::all_of(name.begin(), name.end(), [](char c) { return std::isalnum(c); }))
    {
        return false;
    }
    std::string upper(name);
    std::transform(upper.begin(), upper.end(), upper.begin(), ::toupper);
    return openMMResidues.find(upper) == openMMResidues.end();
}

//! \return a residue name made from the IUPAC name that is not in used
static std::string generateResidueName(const std::string           &iupac,
                                       const std::set<std::string> &used)
{
    std::string letters;
    for (char c : iupac)
    {
        if (std::isalpha(c))
        {
            letters += std::toupper(c);
        }
    }
    std::vector<std::string> candidates;
    if (letters.size() >= 3)
    {
        candidates.push_back(letters.substr(0, 3));
    }
    if (letters.size() >= 2)
    {
        for (int i = 1; i <= 9; i++)
        {
            candidates.push_back(letters.substr(0, 2) + std::to_string(i));
        }
    }
    for (int i = 1; i <= 999; i++)
    {
        candidates.push_back(gmx::formatString("R%02d", i));
    }
    for (const auto &c : candidates)
    {
        if (validResidueName(c) && used.find(c) == used.end())
        {
            return c;
        }
    }
    GMX_THROW(gmx::InvalidInputError("Ran out of residue names"));
}

std::map<std::string, std::string> openMMResidueNames(MsgHandler                *msghandler,
                                                      const std::vector<ACTMol> &actmols,
                                                      const std::string         &userNames)
{
    // The compounds in order of appearance
    std::vector<std::string> compounds;
    for (const auto &actmol : actmols)
    {
        for (const auto &id : actmol.fragmentHandler()->ids())
        {
            if (std::find(compounds.begin(), compounds.end(), id) == compounds.end())
            {
                compounds.push_back(id);
            }
        }
    }
    const AlexandriaMols              &amols = alexandriaMols();
    std::map<std::string, std::string> names;
    std::set<std::string>              used;
    const auto addName = [&](const std::string &compound, const std::string &name)
    {
        if (!validResidueName(name))
        {
            msghandler->msg(ACTStatus::Error,
                            gmx::formatString("Residue name '%s' should have one to four letters or digits and cannot be a residue known to OpenMM, such as HOH.", name.c_str()));
        }
        else if (names.find(compound) != names.end())
        {
            msghandler->msg(ACTStatus::Error,
                            gmx::formatString("More than one residue name for %s", compound.c_str()));
        }
        else if (!used.insert(name).second)
        {
            msghandler->msg(ACTStatus::Error,
                            gmx::formatString("Residue name %s is used for more than one compound", name.c_str()));
        }
        else
        {
            names.insert({ compound, name });
        }
    };
    std::string entries(userNames);
    std::replace(entries.begin(), entries.end(), ',', ' ');
    std::vector<std::string> unnamed;
    for (const auto &entry : gmx::splitString(entries))
    {
        auto eq = entry.find('=');
        if (eq == std::string::npos)
        {
            unnamed.push_back(entry);
            continue;
        }
        auto key  = entry.substr(0, eq);
        auto amol = amols.findMol(key);
        const auto cptr = std::find_if(compounds.begin(), compounds.end(),
                                       [&](const std::string &id)
                                       {
                                     auto known = amols.findInChi(id);
                                     return (id == key ||
                                             (amol && amol->inchi == id) ||
                                             (known && known->iupac == key));
                                 });
        if (cptr == compounds.end())
        {
            msghandler->msg(ACTStatus::Error,
                            gmx::formatString("No compound %s for residue name %s",
                                              key.c_str(), entry.substr(eq+1).c_str()));
        }
        else
        {
            addName(*cptr, entry.substr(eq+1));
        }
    }
    // The names without compound are for the remaining compounds in order
    size_t next = 0;
    for (const auto &compound : compounds)
    {
        if (next < unnamed.size() && names.find(compound) == names.end())
        {
            addName(compound, unnamed[next++]);
        }
    }
    if (next < unnamed.size())
    {
        msghandler->msg(ACTStatus::Error,
                        gmx::formatString("There are %zu residue names but only %zu compounds",
                                          unnamed.size() + names.size() - next, compounds.size()));
    }
    for (const auto &compound : compounds)
    {
        if (names.find(compound) == names.end())
        {
            auto        amol = amols.findInChi(compound);
            const std::string name = generateResidueName(amol ? amol->iupac : "", used);
            used.insert(name);
            names.insert({ compound, name });
        }
    }
    return names;
}

std::map<std::string, std::string> nameResidues(MsgHandler          *msghandler,
                                                std::vector<ACTMol> *actmols,
                                                const std::string   &userNames)
{
    auto names = openMMResidueNames(msghandler, *actmols, userNames);
    if (!msghandler->ok())
    {
        return {};
    }
    for (auto &actmol : *actmols)
    {
        const auto &fragIds    = actmol.fragmentHandler()->ids();
        const auto &topologies = actmol.fragmentHandler()->topologies();
        for (size_t fragment = 0; fragment < topologies.size(); fragment++)
        {
            const auto name = names.find(fragIds[fragment]);
            if (name == names.end())
            {
                continue;
            }
            for (const auto &atom : topologies[fragment].atoms())
            {
                if (atom.residueNumber() >= 0)
                {
                    actmol.topologyPtr()->setResidueName(atom.residueNumber(), name->second);
                }
            }
        }
    }
    return names;
}

void writeOpenMM(MsgHandler                               *msghandler,
                 const std::string                        &fileName,
                 const ForceField                         *pd,
                 const std::vector<ACTMol>                &actmols,
                 double                                    mDrude,
                 int                                       ntrain,
                 bool                                      addNumbersToAtoms,
                 const std::map<std::string, std::string> &residueNames)
{
    rmapyyyOpenMM.clear();

    OpenMMWriter writer(mDrude, addNumbersToAtoms, ntrain,
                        residueNames.empty() ? openMMResidueNames(msghandler, actmols, "") : residueNames);
    writer.writeXml(msghandler, fileName, pd, actmols);
}

} // namespace alexandria
