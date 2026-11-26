module KiroSolutions

using JSON

export ecrire_solution

"""
    ecrire_solution(chemin, solution)

Écrit les affectations `solution.x` et les réutilisations `solution.y`
au format JSON de soumission KIRO. Les routes utilisent les identifiants d'origine.
"""
function ecrire_solution(chemin::AbstractString, solution)
    mkpath(dirname(abspath(chemin)))
    open(chemin, "w") do fichier
        JSON.print(fichier, Dict("x" => solution.x, "y" => solution.y), 2)
        println(fichier)
    end
    return chemin
end

end # module
