
////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2025 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

#include "NCPluginFactory.hh"
#include "NCPhysicsModel.hh"
#include "NCScatterCache.hh"

namespace NCPluginNamespace {

  class PluginScatter final : public NC::ProcImpl::ScatterIsotropicMat {
  public:

    //The factory wraps our custom PhysicsModel helper class in an NCrystal API
    //Scatter class.

    const char * name() const noexcept override
    {
      return NCPLUGIN_NAME_CSTR "Model";
    }

    PluginScatter( std::shared_ptr<const PhysicsModel> pm ) : m_pm(std::move(pm)) {}

    NC::CrossSect
    crossSectionIsotropic( NC::CachePtr& cache,
                           NC::NeutronEnergy ekin ) const override
    {
      //The PhysicsModel wraps a single process, which can use our cache:
      return NC::CrossSect{ m_pm->calcCrossSection(cache, ekin.dbl()) };
    }

    NC::ScatterOutcomeIsotropic
    sampleScatterIsotropic( NC::CachePtr& cache,
                            NC::RNG& rng,
                            NC::NeutronEnergy ekin ) const override
    {
      auto outcome = m_pm->sampleScatteringEvent( cache, rng, ekin.dbl() );
      return { NC::NeutronEnergy{outcome.ekin_final},
               NC::CosineScatAngle{outcome.mu} };
    }

  private:
    std::shared_ptr<const PhysicsModel> m_pm;
  };

}

const char * NCP::PluginFactory::name() const noexcept
{
  //Factory name. Keep this standardised form please:
  return NCPLUGIN_NAME_CSTR "Factory";
}

////////////////////////////////////////////////////////////////////////////////
//                                                                            //
// Here follows the factory logic, for how the physics model provided by the  //
// plugin should be combined with existing models in NCrystal.                //
//                                                                            //
// In the silly example here, we want our custom physics model to replace the //
// existing incoherent-elastic model of NCrystal with our own model.          //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

NC::Priority
NCP::PluginFactory::query( const NC::FactImpl::ScatterRequest& cfg ) const
{
  //Must return value >0 if we should do something, and a value higher than
  //100 means that we take precedence over the standard NCrystal factory.
  //
  //Note that we must take over even when inelas is disabled (e.g. by
  //"comp=coh_elas"), since our model also contains the (quasi-)elastic
  //scattering, which must then not be added by the standard factory.

  //Load input data and check if is something we want to handle:
  if ( ! PhysicsModel::isApplicable( cfg.info() ) )
    return NC::Priority::Unable;

  //Ok, all good. Tell the framework that we want to deal with this, with a
  //higher priority than the standard factory gives (which is 100):
  return NC::Priority{999};
}

NC::ProcImpl::ProcPtr
NCP::PluginFactory::produce( const NC::FactImpl::ScatterRequest& cfg ) const
{
  //Ok, we are selected as the provider! Our model provides the complete
  //(coherent+incoherent, elastic+inelastic) scattering of the liquid, and is
  //labelled as the "inelas" component. So the standard elastic components are
  //always disabled, and our model is only added if inelas is enabled:

  auto sc_std = globalCreateScatter( cfg.modified("inelas=0;incoh_elas=0;coh_elas=0") );

  if ( cfg.get_inelas()=="none"
       || cfg.get_inelas()=="0"
       || cfg.get_inelas()=="false"
       || cfg.get_inelas()=="sterile" )
    return sc_std;//inelastic disabled, only return remaining physics (if any).

  //Create our own scatter model:

#if NCRYSTAL_VERSION >= 4004007
  const int knllux = cfg.get_knllux();
#else
  const int knllux = -1;
#endif
  auto sc_ourmodel
    = NC::makeSO<PluginScatter>( cachedPhysicsModel( cfg.info(),
                                                     cfg.get_vdoslux(),
                                                     knllux ) );

  //Combine with any other physics (e.g. SANS) and return:
  return combineProcs( sc_std, sc_ourmodel );
}
