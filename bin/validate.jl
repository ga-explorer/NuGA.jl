# Command line of the validations, for example: julia --project=. bin/validate.jl witt-space --trials 100 --min 2 --max 6
using NuGA
exit(NuGA.Validations.main(ARGS) == 0 ? 0 : 1)
