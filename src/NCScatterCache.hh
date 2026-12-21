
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


#ifndef NCPlugin_ScatterCache_hh
#define NCPlugin_ScatterCache_hh

#include "NCPhysicsModel.hh"

namespace NCPluginNamespace {

  //Cached creation of PhysicsModel objects, which are expensive to create, so
  //they are reused between scatter requests for the same material (e.g. with
  //different comp=... values) or the same request after clearing other caches:
  std::shared_ptr<const PhysicsModel> cachedPhysicsModel( const NC::Info&,
                                                          int vdoslux,
                                                          int knllux );

}

#endif
