include("KiroColonnes.jl")
using .KiroColonnes

function ecrire_solution_atomique(chemin, solution)
    mktemp(dirname(chemin)) do temporaire, io
        close(io)
        ecrire_solution(temporaire, solution)
        Base.Filesystem.rename(temporaire, chemin)
    end
end

function exporter_améliorations(chemin)
    chemin = abspath(chemin)
    parent = dirname(chemin)
    mkpath(parent)
    prefixe = first(splitext(basename(chemin))) * "-ameliorations-"
    dossier = mktempdir(parent; prefix=prefixe, cleanup=false)
    numero = Ref(0)

    function exporter(solution, cout)
        numero[] += 1
        copie = joinpath(dossier, "solution-" * lpad(numero[], 4, '0') * ".json")
        ecrire_solution_atomique(copie, solution)
        ecrire_solution_atomique(chemin, solution)
        println("Solution ", numero[], " | ", round(cout; digits=2), " USD | ", copie)
        flush(stdout)
        return
    end
    return exporter, dossier
end

function main(args)
    2 <= length(args) <= 5 ||
        error("Usage : julia --project=. resoudre.jl INSTANCE.json SOLUTION.json [ITÉRATIONS_LP] [SECONDES_MIP] [SECONDES_LP]")
    KiroColonnes.afficher_progression(true, "Lecture de l’instance ", args[1], "…")
    # Afficher le lancement avant la compilation du solveur lors du premier appel.
    return Base.invokelatest(lancer, args)
end

function lancer(args)
    instance = lire_instance(args[1])
    KiroColonnes.afficher_progression(true, "Instance lue : ", length(instance.flux), " flux, ",
                                        length(instance.scenarios), " scénarios.")
    iterations = length(args) >= 3 ? parse(Int, args[3]) : 40
    secondes_mip = length(args) >= 4 ? parse(Float64, args[4]) : 60.0
    secondes_lp = length(args) >= 5 ? parse(Float64, args[5]) : 120.0
    exporter, dossier = exporter_améliorations(args[2])
    resultat = resoudre(instance; max_iterations=iterations, secondes_lp, secondes_mip,
                        trace=true, sur_amelioration=exporter)
    println("Meilleure solution : ", abspath(args[2]))
    println("Historique : ", dossier)
    println("Coût maximal : ", resultat.cout, " USD")
    println("Borne inférieure issue de la relaxation : ", resultat.borne_inferieure, " USD")
    println("Valeur de la relaxation complète : ", something(resultat.borne_lp, "tarification non convergée"))
    println("Dernier maître linéaire : ", resultat.statut_lp)
    println("Maître entier : ", resultat.statut_mip, resultat.repli_spot ? " (solution de secours SPOT)" : "")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
