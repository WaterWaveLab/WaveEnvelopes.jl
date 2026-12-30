// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show: manual.with(subtitle:"When a wave grows",opening:[
  A uniform wave starts with two small neighbours. Their interaction generates further waves. As they come into phase near the centre, the amplitude more than doubles. A calculation can preserve the total action to eleven decimal places and still miss the peak.

  #drawing("focus",placement:none,width:99%,caption:[A modulation of one per cent focuses and spreads again. The field shows the computed envelope modulus in a centred period. The curves follow the centre and the rightmost node. The largest sample is #number("height") at time #number("time").]) <fig-focus>

  WaveEnvelopes follows weakly nonlinear surface waves across sixteen constructors (presented in twenty equation entries covering alternative scalings, forms and forcing) in one and two horizontal dimensions, in time and along fetch. The first chapters start with a disturbance small enough to predict, follow transfers and balances in random seas, and compare unidirectional equations in metres against the full equations of water. The later chapters extend the theory to two-dimensional packets, spatial wave-flume propagation and mild shoaling, crossing seas, constant vorticity, opposing currents and lateral jets, wind and viscosity, capillary–gravity waves and quadratic resonances, followed by five worked tutorials and the side-by-side model catalogue.
],guide:[
  #v(3mm)
  *Four starting points.* For an individual wave run the first program and check @resolution. For a statistical experiment start with @count, then decide how to sample the rates in @drift. To choose an equation for a measured wave, start with @choose-equation, or work directly through the five guided tutorials in @tutorials. All twenty equation entries covering the sixteen constructors stand side by side in @models. The #link("https://waterwavelab.org/docs/WaveEnvelopes/")[web pages] give runnable examples for every public name.

  *Install in Julia 1.10 or later.* Add the General registry and WaterWaveRegistry once per depot (`Pkg.Registry.add("General")`; `Pkg.Registry.add(Pkg.RegistrySpec(url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"))`), then run `Pkg.add("WaveEnvelopes")`.

  The author thanks Dr. Francesco Carbone for their joint work on wave turbulence.
])
#include "train.typ"
#include "sea.typ"
#include "driven.typ"
#include "spectrum.typ"
#include "water.typ"
#include "derivation.typ"
#include "bottom.typ"
#include "groups.typ"
#include "choice.typ"
#include "planar.typ"
#include "fetch.typ"
#include "ocean.typ"
#include "forcing_resonances.typ"
#include "tutorials.typ"
#pagebreak(weak:true)
#include "models.typ"
#pagebreak()
= Calls and sources <names>
#reference()
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
