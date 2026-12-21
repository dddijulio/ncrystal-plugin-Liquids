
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


#include "NCScatterCache.hh"
#include "NCrystal/internal/fact_utils/NCFactoryUtils.hh"
#include <tuple>

namespace NCPluginNamespace {
  namespace {

    //Cache map key is (Info unique id, vdoslux, knllux). Unique ids are never
    //reused, so the Info object is only needed (via the "thick" key) while
    //creating the model:
    using PMKeyThin = std::tuple<std::uint64_t,int,int>;
    struct PMKeyThick {
      PMKeyThin key_thin;
      const NC::Info* info;
    };

    struct PMKeyThinner {
      using key_type = PMKeyThick;
      using thinned_key_type = PMKeyThin;
      template <class TMap>
      static typename TMap::mapped_type&
      cacheMapLookup( TMap& map, const key_type& key,
                      NC::Optional<thinned_key_type>& )
      {
        return map[key.key_thin];
      }
    };

    class PMFactory final
      : public NC::CachedFactoryBase<PMKeyThick,PhysicsModel,5,PMKeyThinner> {
    public:
      const char* factoryName() const override
      {
        return NCPLUGIN_NAME_CSTR "PhysicsModelFactory";
      }
      std::string keyToString( const PMKeyThick& key ) const override
      {
        std::ostringstream ss;
        ss << "(Info id=" << std::get<0>(key.key_thin)
           << ";vdoslux=" << std::get<1>(key.key_thin)
           << ";knllux=" << std::get<2>(key.key_thin) << ")";
        return ss.str();
      }
    protected:
      ShPtr actualCreate( const PMKeyThick& key ) const override
      {
        return std::make_shared<const PhysicsModel>
          ( PhysicsModel::createFromInfo( *key.info,
                                          std::get<1>(key.key_thin),
                                          std::get<2>(key.key_thin) ) );
      }
    };

  }
}

std::shared_ptr<const NCP::PhysicsModel>
NCP::cachedPhysicsModel( const NC::Info& info, int vdoslux, int knllux )
{
  static PMFactory s_factory;
  return s_factory.create( PMKeyThick{ PMKeyThin{ info.getUniqueID().value,
                                                  vdoslux, knllux },
                                       &info } );
}
