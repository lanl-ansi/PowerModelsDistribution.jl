using PowerModelsDistribution, Ipopt
using JSON 

include("../data_model/utils_ravens.jl")

File = "test/data/ravens/ravens_case3_unbalanced.json"
outFile = "test/data/ravens/out_3_unbal.json"
nw = RavensModel(File) 
nw_jsonStyle = JSON.parsefile(File)
nw_math = transform_data_model(nw)
r = solve_mc_opf(nw_math, ACPUPowerModel, Ipopt.Optimizer)
rawRavensSolution = transform_solution_ravens(r["solution"], nw_math)

r_s_d = _recursive_dict_get(rawRavensSolution, ["AnalysisResult"], Dict())

function Recursive_merge_dict(dict1::Union{Dict{String,Any},RavensModel,JSON.Object{String,Any}},dict2::Union{Dict{String,Any},RavensModel,JSON.Object{String,Any}})
   # function for simple recursive merge; user is in charge of assigning nested dictionary level 

    # TODO: needs logic to raise error on replacement. 

   for (key,value) in dict2
        if key in keys(dict1)
            if dict1[key] isa Dict{String,Any} && value isa Dict{String,Any}
                Recursive_merge_dict(dict1[key],value)                
            else 
                dict1[key] = value
            end
        else   
            dict1[key] = value 
        end
   end

   return dict1
end

CombinedRavensDict = Recursive_merge_dict(nw_jsonStyle,Dict{String,Any}("AnalysisResults"  => r_s_d))

using JSON 

open(outFile, "w") do io
    JSON.print(io, CombinedRavensDict, 2)
end
