# Recherche tabou pour KIRO 2026
#
# Cette première version optimise les affectations x et impose y = 0.
# Elle est donc une heuristique robuste valide, mais ne valorise pas encore
# la réutilisation des conteneurs. Voir les explications dans la réponse.
#
# Utilisation :
#   julia tabu_kiro.jl instance.json solution.json
#
# KiroInstances.jl doit être dans le même répertoire.

using Random
using JSON

include("KiroInstances.jl")
using .KiroInstances

# -------------------------------------------------------------------
# Représentation d'une solution
#
# Pour chaque flux f :
#   choix[f] = 0 : tout le flux passe par sa route SPOT
#   choix[f] = r : q[f] conteneurs passent par r et n_f-q[f] par SPOT
#
# On garde toujours au moins un conteneur sur SPOT lorsqu'une route
# commerciale est choisie. SPOT étant disponible dans tous les scénarios,
# cela garantit qu'un flux conserve une route de secours.
# -------------------------------------------------------------------

function routes_spot(inst::Instance)
    result = zeros(Int, length(inst.flux))
    for (f, flux) in enumerate(inst.flux)
        rs = [r for r in flux.routes
              if inst.routes[r].compagnie == inst.compagnie_spot]
        length(rs) == 1 || error("Le flux $(flux.id) doit avoir exactement une route SPOT")
        result[f] = only(rs)
    end
    return result
end

cout_unitaire(r::Route) =
    2 * r.cout_camion_depart + r.cout_maritime + 2 * r.cout_camion_arrivee

function solution_initiale(inst::Instance)
    return zeros(Int, length(inst.flux)), zeros(Int, length(inst.flux))
end

# Construit les x réalisés dans un scénario, en appliquant exactement
# la règle de reroutage du sujet.
function realisation_scenario(inst, choix, q, spot, scenario)
    x = zeros(Int, length(inst.routes))
    indisponibles = scenario.routes_indisponibles

    for (f, flux) in enumerate(inst.flux)
        r = choix[f]
        rs = spot[f]
        n = flux.volume

        if r == 0
            x[rs] = n
        elseif r in indisponibles
            # La route commerciale tombe en panne : tout passe par SPOT.
            x[rs] = n
        else
            # Route commerciale disponible : répartition nominale.
            x[r] = q[f]
            x[rs] = n - q[f]
        end
    end
    return x
end

# Vérifie toutes les contraintes qui dépendent du scénario et calcule
# le coût complet de ce scénario. La réutilisation est nulle ici (y = 0).
function cout_et_faisabilite_scenario(inst, x)
    charge_ports = zeros(Int, length(inst.ports))
    charge_compagnies = zeros(Int, length(inst.compagnies))
    sites_compagnies = [Set{Int}() for _ in inst.compagnies]

    cout_total = 0.0

    for (ri, route) in enumerate(inst.routes)
        quantite = x[ri]
        quantite == 0 && continue

        f = route.flux
        flux = inst.flux[f]
        m = route.compagnie

        charge_ports[route.port_depart] += quantite
        charge_ports[route.port_arrivee] += quantite
        charge_compagnies[m] += quantite

        push!(sites_compagnies[m], flux.site_depart)
        push!(sites_compagnies[m], flux.site_arrivee)

        cout_total += cout_unitaire(route) * quantite
    end

    # Capacités des ports.
    for (p, port) in enumerate(inst.ports)
        charge_ports[p] <= port.capacite_manutention || return (false, Inf)
    end

    # Capacités et nombre maximal de sites des compagnies.
    for (m, compagnie) in enumerate(inst.compagnies)
        charge_compagnies[m] <= compagnie.capacite_transport || return (false, Inf)

        if m != inst.compagnie_spot
            length(sites_compagnies[m]) <= compagnie.max_sites || return (false, Inf)

            # Une compagnie utilisée doit recevoir au moins alpha * trans.
            if charge_compagnies[m] > 0
                seuil = inst.alpha * compagnie.capacite_transport
                charge_compagnies[m] + 1e-9 >= seuil || return (false, Inf)
            end
        end

        # Coût fixe par couple compagnie-site effectivement utilisé.
        cout_total += compagnie.cout_fixe * length(sites_compagnies[m])
    end

    return (true, cout_total)
end

# Évalue une solution sur tous les scénarios. L'objectif est le maximum
# des coûts de scénario.
function evaluer(inst, choix, q, spot)
    pire_cout = 0.0

    for scenario in inst.scenarios
        x_s = realisation_scenario(inst, choix, q, spot, scenario)
        faisable, cout = cout_et_faisabilite_scenario(inst, x_s)
        faisable || return (false, Inf)
        pire_cout = max(pire_cout, cout)
    end

    return (true, pire_cout)
end

function routes_par_compagnie(inst, f, m)
    return [r for r in inst.flux[f].routes
            if inst.routes[r].compagnie == m &&
               inst.routes[r].compagnie != inst.compagnie_spot]
end

# Produit un voisin. Les mouvements par paquet sont importants :
# la contrainte alpha * trans peut rendre impossible le déplacement
# isolé d'un flux vers une compagnie.
function proposer_voisin(inst, choix, q, spot, rng)
    nouv_choix = copy(choix)
    nouv_q = copy(q)
    nf = length(inst.flux)
    compagnies = [m for m in eachindex(inst.compagnies)
                  if m != inst.compagnie_spot]

    mouvement = rand(rng, 1:4)

    if mouvement == 1 && !isempty(compagnies)
        # Activation / alimentation d'une compagnie par plusieurs flux.
        m = rand(rng, compagnies)
        compagnie = inst.compagnies[m]
        charge_actuelle = sum(
            (choix[f] != 0 && inst.routes[choix[f]].compagnie == m) ? q[f] : 0
            for f in 1:nf
        )
        seuil = ceil(Int, inst.alpha * compagnie.capacite_transport)

        eligibles = [f for f in 1:nf
                     if !isempty(routes_par_compagnie(inst, f, m)) &&
                        !(choix[f] != 0 && inst.routes[choix[f]].compagnie == m)]
        shuffle!(rng, eligibles)

        if charge_actuelle < seuil
            # On ajoute des flux jusqu'à atteindre le minimum contractuel.
            for f in eligibles
                routes_m = routes_par_compagnie(inst, f, m)
                isempty(routes_m) && continue
                route = rand(rng, routes_m)
                n = inst.flux[f].volume
                n <= 1 && continue

                qnew = min(n - 1, compagnie.capacite_transport - charge_actuelle)
                qnew <= 0 && continue

                nouv_choix[f] = route
                nouv_q[f] = qnew
                charge_actuelle += qnew
                charge_actuelle >= seuil && break
            end
        else
            # Compagnie déjà active : on modifie un flux qui lui est affecté.
            actifs = [f for f in 1:nf
                      if choix[f] != 0 && inst.routes[choix[f]].compagnie == m]
            if !isempty(actifs)
                f = rand(rng, actifs)
                n = inst.flux[f].volume
                if n > 1
                    nouv_q[f] = rand(rng, 1:(n-1))
                    routes_m = routes_par_compagnie(inst, f, m)
                    !isempty(routes_m) && (nouv_choix[f] = rand(rng, routes_m))
                end
            end
        end

    elseif mouvement == 2 && !isempty(compagnies)
        # Désactivation complète d'une compagnie.
        actives = [m for m in compagnies if any(
            f -> choix[f] != 0 && inst.routes[choix[f]].compagnie == m, 1:nf
        )]
        if !isempty(actives)
            m = rand(rng, actives)
            for f in 1:nf
                if choix[f] != 0 && inst.routes[choix[f]].compagnie == m
                    nouv_choix[f] = 0
                    nouv_q[f] = 0
                end
            end
        end

    elseif mouvement == 3
        # Changement de route ou de fraction pour un flux.
        f = rand(rng, 1:nf)
        n = inst.flux[f].volume
        candidates = [r for r in inst.flux[f].routes
                      if inst.routes[r].compagnie != inst.compagnie_spot]
        if !isempty(candidates) && n > 1
            nouv_choix[f] = rand(rng, candidates)
            nouv_q[f] = rand(rng, 1:(n-1))
        else
            nouv_choix[f] = 0
            nouv_q[f] = 0
        end

    else
        # Retour d'un flux vers SPOT (mouvement de diversification / retrait).
        f = rand(rng, 1:nf)
        nouv_choix[f] = 0
        nouv_q[f] = 0
    end

    return nouv_choix, nouv_q
end

function cle_affectation(route, quantite)
    return (route, quantite)
end

function recherche_tabou(inst::Instance;
                         iterations::Int = 400,
                         voisins_par_iteration::Int = 30,
                         tenure::Int = 8,
                         graine::Int = 1,
                         iterations_sans_progres::Int = 100)

    rng = MersenneTwister(graine)
    spot = routes_spot(inst)

    choix, q = solution_initiale(inst)
    faisable, cout = evaluer(inst, choix, q, spot)
    faisable || error("La solution tout-SPOT devrait être réalisable selon le sujet.")

    meilleur_choix = copy(choix)
    meilleur_q = copy(q)
    meilleur_cout = cout

    courant_cout = cout
    # Une affectation antérieure est interdite jusqu'à l'itération indiquée.
    tabou = Dict{Tuple{Int,Int,Int},Int}()

    derniere_amelioration = 0

    for it in 1:iterations
        candidat_choix = nothing
        candidat_q = nothing
        candidat_cout = Inf
        candidat_modifies = Int[]

        for _ in 1:voisins_par_iteration
            vchoix, vq = proposer_voisin(inst, choix, q, spot, rng)

            modifies = [f for f in eachindex(choix)
                        if choix[f] != vchoix[f] || q[f] != vq[f]]
            isempty(modifies) && continue

            ok, valeur = evaluer(inst, vchoix, vq, spot)
            ok || continue

            interdit = any(
                get(tabou, (f, vchoix[f], vq[f]), 0) > it
                for f in modifies
            )

            # Aspiration : on autorise un mouvement tabou s'il bat le meilleur.
            if interdit && valeur >= meilleur_cout - 1e-8
                continue
            end

            if valeur < candidat_cout
                candidat_choix = vchoix
                candidat_q = vq
                candidat_cout = valeur
                candidat_modifies = modifies
            end
        end

        # Aucun voisin faisable trouvé : on poursuit avec de nouveaux tirages.
        if candidat_choix === nothing
            if it - derniere_amelioration >= iterations_sans_progres
                break
            end
            continue
        end

        # Mémoriser les anciennes affectations pour interdire le retour immédiat.
        for f in candidat_modifies
            tabou[(f, choix[f], q[f])] = it + tenure
        end

        choix = candidat_choix
        q = candidat_q
        courant_cout = candidat_cout

        if courant_cout < meilleur_cout - 1e-8
            meilleur_cout = courant_cout
            meilleur_choix = copy(choix)
            meilleur_q = copy(q)
            derniere_amelioration = it
        end
    end

    return (
        choix = meilleur_choix,
        q = meilleur_q,
        cout = meilleur_cout,
        spot = spot
    )
end

# Écrit le format de sortie KIRO : seules les valeurs non nulles de x et y.
# Cette version pose volontairement y = [].
function ecrire_solution(inst::Instance, resultat, chemin::AbstractString)
    x_json = Any[]

    for f in eachindex(inst.flux)
        route = resultat.choix[f]
        n = inst.flux[f].volume
        spot = resultat.spot[f]

        if route == 0
            push!(x_json, Dict("route" => inst.routes[spot].id, "n" => n))
        else
            q = resultat.q[f]
            if q > 0
                push!(x_json, Dict("route" => inst.routes[route].id, "n" => q))
            end
            if n - q > 0
                push!(x_json, Dict("route" => inst.routes[spot].id, "n" => n - q))
            end
        end
    end

    open(chemin, "w") do io
        JSON.print(io, Dict("x" => x_json, "y" => Any[]), 2)
    end
end

function main()
    length(ARGS) >= 1 || error("Usage : julia tabu_kiro.jl instance.json [solution.json]")
    entree = ARGS[1]
    sortie = length(ARGS) >= 2 ? ARGS[2] : "solution.json"

    inst = lire_instance(entree)
    println("Instance : ", inst.nom)
    println("Flux : ", length(inst.flux),
            " | Routes : ", length(inst.routes),
            " | Scénarios : ", length(inst.scenarios))

    debut = time()
    resultat = recherche_tabou(inst)
    duree = time() - debut

    ecrire_solution(inst, resultat, sortie)

    println("Meilleur coût robuste trouvé : ", resultat.cout)
    println("Temps : ", round(duree, digits=2), " s")
    println("Solution écrite dans : ", sortie)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
