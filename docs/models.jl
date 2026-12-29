# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Every public name with a capital letter builds a model. Its gains and losses are options.
using WaveEnvelopes
ismodel(name) = isuppercase(first(string(name))) && name != :WaveEnvelopes
foreach(println, filter(ismodel, names(WaveEnvelopes)))
println("deep water")
# The options `form` and `depth` of the Dysthe equation change its terms.
foreach(println, ("elevation", "finite depth"))
foreach(println, intersect((:damping, :growth, :noise), fieldnames(WaveEnvelopes.Sea)))
