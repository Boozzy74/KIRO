module KiroColonnes

include("KiroInstances.jl")
include("KiroSolutions.jl")

using JuMP, Gurobi
using .KiroInstances
using .KiroSolutions: ecrire_solution

export lire_instance, resoudre, ecrire_solution

# Un support (r, 0) désigne une route seule. (r, u) désigne deux routes.
const Support = Tuple{Int,Int}
const UNITE_OBJECTIF = 1_000.0 # Le maître minimise un coût exprimé en milliers de dollars.

function donnees(instance)
    nr, ns = length(instance.routes), length(instance.scenarios)
    disponible = trues(nr, ns)
    for (s, scenario) in enumerate(instance.scenarios), r in scenario.routes_indisponibles
        disponible[r, s] = false
    end

    couts = [(r.cout_maritime + 2r.cout_camion_depart + 2r.cout_camion_arrivee) / UNITE_OBJECTIF
             for r in instance.routes]
    sites_route = map(instance.routes) do r
        f = instance.flux[r.flux]
        f.site_depart == f.site_arrivee ? [f.site_depart] : [f.site_depart, f.site_arrivee]
    end
    departs = Dict{Tuple{Int,Int},Vector{Int}}()
    for (r, route) in enumerate(instance.routes)
        f = instance.flux[route.flux]
        push!(get!(() -> Int[], departs, (f.site_depart, route.compagnie)), r)
    end
    reprises = Tuple{Int,Int,Int,Float64}[]
    for (r, route) in enumerate(instance.routes)
        site = instance.flux[route.flux].site_arrivee
        instance.sites[site].capacite_reutilisation == 0 && continue
        for u in get(departs, (site, route.compagnie), Int[])
            gain = (route.cout_camion_arrivee + instance.routes[u].cout_camion_depart) / UNITE_OBJECTIF
            gain > 0 && push!(reprises, (r, u, site, gain))
        end
    end
    return (; disponible, couts, sites_route, reprises)
end

function maitre(instance, d, optimiseur, trace)
    modele = Model(optimiseur)
    configurer_journal!(modele, trace)
    set_optimizer_attribute(modele, "Method", 1)
    ns, nr = length(instance.scenarios), length(instance.routes)
    nf, nm = length(instance.flux), length(instance.compagnies)
    nt, np = length(instance.sites), length(instance.ports)
    compagnies, ports, sites = instance.compagnies, instance.ports, instance.sites
    minimum = [m == instance.compagnie_spot ? 0 : instance.alpha * compagnies[m].capacite_transport
               for m in 1:nm]
    flux_par_echange = [BitSet() for _ in 1:nm, _ in 1:nt]
    for (r, route) in enumerate(instance.routes), t in d.sites_route[r]
        push!(flux_par_echange[route.compagnie, t], route.flux)
    end
    max_echange = [min(compagnies[m].capacite_transport,
                      sum((instance.flux[f].volume for f in flux_par_echange[m, t]); init=0))
                   for m in 1:nm, t in 1:nt]

    @variable(modele, z >= 0)
    @variable(modele, volume[1:nr] >= 0)
    @variable(modele, 0 <= active[1:nm, 1:ns] <= 1)
    @variable(modele, 0 <= echange[1:nm, 1:nt, 1:ns] <= 1)
    spot = instance.compagnie_spot
    nb_sites_spot = count(>(0), max_echange[spot, :])
    for s in 1:ns
        fix(active[spot, s], 1; force=true)
        for m in 1:nm, t in 1:nt
            if max_echange[m, t] == 0
                fix(echange[m, t, s], 0; force=true)
            elseif m == spot && nb_sites_spot <= compagnies[spot].max_sites
                fix(echange[m, t, s], 1; force=true)
            end
        end
    end
    @objective(modele, Min, z)
    # Les coefficients des colonnes sont ajoutés après création des lignes.
    @constraint(modele, choix[f=1:nf], 0 * z == (instance.flux[f].volume > 0 ? 1 : 0))
    @constraint(modele, nominal[r=1:nr], -volume[r] == 0)
    @constraint(modele, fournit[r=1:nr], -volume[r] <= 0)
    @constraint(modele, recoit[r=1:nr], -volume[r] <= 0)
    @constraint(modele, reutilise[t=1:nt], 0 * z <= sites[t].capacite_reutilisation)
    @constraint(modele, manut[p=1:np, s=1:ns], 0 * z <= ports[p].capacite_manutention)
    @constraint(modele, transport[m=1:nm, s=1:ns], -compagnies[m].capacite_transport * active[m, s] <= 0)
    @constraint(modele, contrat[m=1:nm, s=1:ns], -minimum[m] * active[m, s] >= 0)
    @constraint(modele, lien[m=1:nm, t=1:nt, s=1:ns],
                -max_echange[m, t] * echange[m, t, s] <= 0)
    @constraint(modele, max_sites[m=1:nm, s=1:ns],
                sum(echange[m, t, s] for t in 1:nt) <= compagnies[m].max_sites)
    @constraint(modele, objectif[s=1:ns],
                sum((compagnies[m].cout_fixe / UNITE_OBJECTIF) * echange[m, t, s]
                    for m in 1:nm, t in 1:nt) - z <= 0)
    return (; modele, z, volume, active, echange, choix, nominal, fournit, recoit,
            reutilise, manut, transport, contrat, lien, objectif)
end

function configurer_journal!(modele, trace)
    if trace
        unset_silent(modele)
        set_optimizer_attribute(modele, "DisplayInterval", 5)
    else
        set_silent(modele)
    end
end

function afficher_progression(trace, message...)
    trace || return
    println(message...)
    flush(stdout)
end

function coefficient_route!(m, instance, d, var, r, s, n)
    route = instance.routes[r]
    c, p, q = route.compagnie, route.port_depart, route.port_arrivee
    set_normalized_coefficient(m.objectif[s], var, n * d.couts[r] + normalized_coefficient(m.objectif[s], var))
    set_normalized_coefficient(m.transport[c, s], var, n + normalized_coefficient(m.transport[c, s], var))
    set_normalized_coefficient(m.contrat[c, s], var, n + normalized_coefficient(m.contrat[c, s], var))
    for port in (p, q)
        ligne = m.manut[port, s]
        set_normalized_coefficient(ligne, var, n + normalized_coefficient(ligne, var))
    end
    for t in d.sites_route[r]
        ligne = m.lien[c, t, s]
        set_normalized_coefficient(ligne, var, n + normalized_coefficient(ligne, var))
    end
end

function ajouter_support!(m, instance, d, f, support::Support)
    r, u = support
    n = instance.flux[f].volume
    extremes = u == 0 ? (n,) : (n == 2 ? (1,) : (1, n - 1))
    vars = VariableRef[]
    for k in extremes
        var = @variable(m.modele, lower_bound=0)
        push!(vars, var)
        set_normalized_coefficient(m.choix[f], var, 1)
        set_normalized_coefficient(m.nominal[r], var, k)
        u != 0 && set_normalized_coefficient(m.nominal[u], var, n - k)
        for s in axes(d.disponible, 2)
            if u == 0 || !d.disponible[u, s]
                coefficient_route!(m, instance, d, var, r, s, n)
            elseif !d.disponible[r, s]
                coefficient_route!(m, instance, d, var, u, s, n)
            else
                coefficient_route!(m, instance, d, var, r, s, k)
                coefficient_route!(m, instance, d, var, u, s, n - k)
            end
        end
    end
    return vars
end

function ajouter_reprise!(m, d, reprise)
    r, u, t, gain = reprise
    var = @variable(m.modele, lower_bound=0)
    set_normalized_coefficient(m.fournit[r], var, 1)
    set_normalized_coefficient(m.recoit[u], var, 1)
    set_normalized_coefficient(m.reutilise[t], var, 1)
    for s in axes(d.disponible, 2)
        if d.disponible[r, s] && d.disponible[u, s]
            set_normalized_coefficient(m.objectif[s], var, -gain)
        end
    end
    return var
end

function scores_routes(m, instance, d, poids)
    manut, transport, contrat, lien = dual.(m.manut), dual.(m.transport), dual.(m.contrat), dual.(m.lien)
    scores = zeros(size(d.disponible))
    for s in axes(scores, 2), (r, route) in enumerate(instance.routes)
        c = route.compagnie
        scores[r, s] = -poids[s] * d.couts[r] - transport[c, s] - contrat[c, s] -
                       manut[route.port_depart, s] - manut[route.port_arrivee, s] -
                       sum(lien[c, t, s] for t in d.sites_route[r])
    end
    return scores
end

function prix_supports(m, instance, d, supports, poids, tolerance)
    scores = scores_routes(m, instance, d, poids)
    choix, nominal = dual.(m.choix), dual.(m.nominal)
    resultat = Tuple{Int,Support}[]
    correction = 0.0
    for (f, flux) in enumerate(instance.flux)
        n = flux.volume
        n == 0 && continue
        meilleur, meilleur_prix = (0, 0), 0.0
        for (i, r) in enumerate(flux.routes)
            seul = (r, 0)
            if !haskey(supports[f], seul) && all(view(d.disponible, r, :))
                prix = n * (sum(view(scores, r, :)) - nominal[r]) - choix[f]
                if prix < meilleur_prix
                    meilleur, meilleur_prix = seul, prix
                end
            end
            n < 2 && continue
            for j in (i + 1):length(flux.routes)
                u = flux.routes[j]
                paire = (r, u)
                haskey(supports[f], paire) && continue
                trouve = true
                commun = -choix[f]
                a, b = -nominal[r], -nominal[u]
                for s in axes(scores, 2)
                    if d.disponible[r, s]
                        if d.disponible[u, s]
                            a += scores[r, s]
                            b += scores[u, s]
                        else
                            commun += n * scores[r, s]
                        end
                    elseif d.disponible[u, s]
                        commun += n * scores[u, s]
                    else
                        trouve = false
                        break
                    end
                end
                trouve || continue
                prix = commun + min(a, b) * (n - 1) + max(a, b)
                if prix < meilleur_prix
                    meilleur, meilleur_prix = paire, prix
                end
            end
        end
        correction += meilleur_prix
        meilleur_prix < -tolerance && push!(resultat, (f, meilleur))
    end
    return resultat, correction
end

function prix_reprises(m, instance, d, reprises, poids, tolerance, taille_lot)
    fournit, recoit, reutilise = dual.(m.fournit), dual.(m.recoit), dual.(m.reutilise)
    candidates = Tuple{Float64,Int}[]
    minima = zeros(length(reutilise))
    for (i, (r, u, t, gain)) in enumerate(d.reprises)
        haskey(reprises, i) && continue
        cout_reduit = -fournit[r] - recoit[u] - reutilise[t]
        for s in eachindex(poids)
            if d.disponible[r, s] && d.disponible[u, s]
                cout_reduit += gain * poids[s]
            end
        end
        minima[t] = min(minima[t], cout_reduit)
        cout_reduit < -tolerance && push!(candidates, (cout_reduit, i))
    end
    n = min(taille_lot, length(candidates))
    resultat = n == 0 ? Int[] : last.(partialsort!(candidates, 1:n))
    correction = sum((minima[t] * site.capacite_reutilisation
                      for (t, site) in enumerate(instance.sites)); init=0.0)
    return resultat, correction
end

function completer_supports!(m, instance, d, supports, volumes_lp)
    for (f, flux) in enumerate(instance.flux)
        flux.volume < 2 && continue
        # Le maître linéaire peut mélanger des routes seules. Leur paire peut
        # alors avoir un coût réduit nul et rester utile au maître entier.
        routes = sort(flux.routes; by=r -> -volumes_lp[r])
        retenues = BitSet(Iterators.take((r for r in routes if volumes_lp[r] > 1e-6), 4))
        push!(retenues, only(first(support) for support in keys(supports[f])
                             if instance.routes[first(support)].compagnie == instance.compagnie_spot &&
                                last(support) == 0))
        for (i, r) in enumerate(flux.routes)
            r in retenues || continue
            for j in (i + 1):length(flux.routes)
                u = flux.routes[j]
                u in retenues || continue
                support = (r, u)
                haskey(supports[f], support) && continue
                all(s -> d.disponible[r, s] || d.disponible[u, s], axes(d.disponible, 2)) || continue
                supports[f][support] = ajouter_support!(m, instance, d, f, support)
            end
        end
    end
end

function solution_spot(instance, d)
    charge = zeros(Int, length(instance.routes))
    for (f, flux) in enumerate(instance.flux)
        flux.volume == 0 && continue
        r = only(r for r in flux.routes if instance.routes[r].compagnie == instance.compagnie_spot)
        charge[r] = flux.volume
    end
    # Tous les trajets SPOT d'un site passent par le même port et ont
    # donc la même économie de réutilisation, quel que soit le couple.
    sortants, entrants = copy(charge), copy(charge)
    capacite = [site.capacite_reutilisation for site in instance.sites]
    quantites = Dict{Int,Int}()
    for (i, (r, u, t, _)) in enumerate(d.reprises)
        n = min(sortants[r], entrants[u], capacite[t])
        n > 0 || continue
        quantites[i] = n
        sortants[r] -= n
        entrants[u] -= n
        capacite[t] -= n
    end
    return charge, quantites
end

function demarrage_spot!(m, instance, d, supports, reprises, charge, quantites, cout)
    for i in keys(quantites)
        get!(() -> ajouter_reprise!(m, d, d.reprises[i]), reprises, i)
    end
    for var in all_variables(m.modele)
        set_start_value(var, is_fixed(var) ? fix_value(var) : 0.0)
    end
    for (r, n) in enumerate(charge)
        n == 0 && continue
        f = instance.routes[r].flux
        set_start_value(only(supports[f][(r, 0)]), 1.0)
        set_start_value(m.volume[r], n)
        for s in axes(d.disponible, 2)
            set_start_value(m.active[instance.compagnie_spot, s], 1.0)
            for t in d.sites_route[r]
                set_start_value(m.echange[instance.compagnie_spot, t, s], 1.0)
            end
        end
    end
    for (i, n) in quantites
        set_start_value(reprises[i], n)
    end
    set_start_value(m.z, cout / UNITE_OBJECTIF)
    return
end

function rendre_entier!(m, supports, reprises)
    for variables in (m.active, m.echange)
        for v in variables
            is_fixed(v) && continue
            delete_lower_bound(v)
            delete_upper_bound(v)
            set_binary(v)
        end
    end
    set_integer.(m.volume)
    set_integer.(values(reprises))
    for options in supports
        length(options) <= 1 && continue
        selecteurs = VariableRef[]
        for vars in values(options)
            selecteur = @variable(m.modele, binary=true)
            set_start_value(selecteur, sum(start_value(v) for v in vars))
            @constraint(m.modele, sum(vars) == selecteur)
            push!(selecteurs, selecteur)
        end
        @constraint(m.modele, sum(selecteurs) == 1)
    end
end

function encoder_solution(instance, d, volumes, reprises, quantite)
    x = NamedTuple{(:route, :n),Tuple{Int,Int}}[]
    for (r, valeur) in enumerate(volumes)
        n = round(Int, valeur)
        n != 0 && push!(x, (route=instance.routes[r].id, n=n))
    end
    y = NamedTuple{(:from, :to, :n),Tuple{Int,Int,Int}}[]
    for (i, variable) in reprises
        n = round(Int, quantite(variable))
        n == 0 && continue
        r, u, _, _ = d.reprises[i]
        push!(y, (from=instance.routes[r].id, to=instance.routes[u].id, n=n))
    end
    sort!(y; by=ligne -> (ligne.from, ligne.to))
    return (; x, y)
end

# Renvoie le coût dans le pire scénario, ou nothing pour une décision infaisable.
function cout_decisions(instance, d, x, y)
    affectations = [Tuple{Int,Int}[] for _ in instance.flux]
    nominal = zeros(Int, length(instance.routes))
    for ligne in x
        r = ligne.route + 1
        1 <= r <= length(nominal) && ligne.n > 0 && nominal[r] == 0 || return nothing
        nominal[r] = ligne.n
        push!(affectations[instance.routes[r].flux], (r, ligne.n))
    end
    for (f, routes) in enumerate(affectations)
        length(routes) <= 2 || return nothing
        sum(last, routes; init=0) == instance.flux[f].volume || return nothing
    end
    fournis, recus = zero(nominal), zero(nominal)
    reutilises = zeros(Int, length(instance.sites))
    gains = Tuple{Int,Int,Float64}[]
    for ligne in y
        r, u, n = ligne.from + 1, ligne.to + 1, ligne.n
        1 <= r <= length(nominal) && 1 <= u <= length(nominal) && n > 0 || return nothing
        a, b = instance.routes[r], instance.routes[u]
        t = instance.flux[a.flux].site_arrivee
        a.compagnie == b.compagnie && t == instance.flux[b.flux].site_depart || return nothing
        fournis[r] += n
        recus[u] += n
        reutilises[t] += n
        gain = n * (a.cout_camion_arrivee + b.cout_camion_depart) / UNITE_OBJECTIF
        push!(gains, (r, u, gain))
    end
    # Un report de flux augmente la charge d'une route survivante. Les reprises
    # ne peuvent qu'être annulées, donc leurs capacités se vérifient au nominal.
    all(fournis .<= nominal) && all(recus .<= nominal) || return nothing
    all(reutilises[t] <= site.capacite_reutilisation for (t, site) in enumerate(instance.sites)) ||
        return nothing
    pire = 0.0
    for s in axes(d.disponible, 2)
        cout = 0.0
        manut = zeros(Int, length(instance.ports))
        charge_compagnie = zeros(Int, length(instance.compagnies))
        echanges = falses(length(instance.compagnies), length(instance.sites))
        for (f, routes) in enumerate(affectations)
            isempty(routes) && continue
            survivantes = count(a -> d.disponible[a[1], s], routes)
            survivantes > 0 || return nothing
            for (r, n) in routes
                d.disponible[r, s] || continue
                charge = survivantes == 1 ? instance.flux[f].volume : n
                route = instance.routes[r]
                manut[route.port_depart] += charge
                manut[route.port_arrivee] += charge
                charge_compagnie[route.compagnie] += charge
                cout += charge * d.couts[r]
                for t in d.sites_route[r]
                    echanges[route.compagnie, t] = true
                end
            end
        end
        all(manut[p] <= port.capacite_manutention for (p, port) in enumerate(instance.ports)) ||
            return nothing
        for (m, compagnie) in enumerate(instance.compagnies)
            n = charge_compagnie[m]
            n <= compagnie.capacite_transport || return nothing
            if m != instance.compagnie_spot && n > 0
                n + 1e-7 >= instance.alpha * compagnie.capacite_transport || return nothing
            end
            nb_sites = count(view(echanges, m, :))
            nb_sites <= compagnie.max_sites || return nothing
            cout += nb_sites * compagnie.cout_fixe / UNITE_OBJECTIF
        end
        for (r, u, gain) in gains
            d.disponible[r, s] && d.disponible[u, s] && (cout -= gain)
        end
        pire = max(pire, cout)
    end
    return pire * UNITE_OBJECTIF
end

"""
    resoudre(instance; max_iterations=40, secondes_lp=120, secondes_mip=60,
             lot_reprises=1000, trace=false, sur_amelioration=nothing)

Génère des colonnes pour le maître linéaire, puis cherche des décisions entières
dans le maître restreint. Le résultat contient `solution` (pour KiroSolutions),
`cout`, `borne_inferieure`, `borne_lp` (si la tarification converge) et les
statuts de résolution. Les coûts et les bornes sont exprimés en USD.
`sur_amelioration(solution, cout)` reçoit la solution SPOT initiale, puis
chaque solution entière faisable dont le coût dans le pire scénario diminue.
"""
function resoudre(instance::Instance; max_iterations::Int=40, secondes_lp::Real=120,
                  secondes_mip::Real=60, lot_reprises::Int=1000, trace::Bool=false,
                  sur_amelioration=nothing)
    max_iterations >= 0 || throw(ArgumentError("max_iterations doit être positif ou nul"))
    secondes_lp >= 0 || throw(ArgumentError("secondes_lp doit être positif ou nul"))
    secondes_mip >= 0 || throw(ArgumentError("secondes_mip doit être positif ou nul"))
    lot_reprises > 0 || throw(ArgumentError("lot_reprises doit être strictement positif"))
    afficher_progression(trace, "Préparation des scénarios et de la solution SPOT…")
    d = donnees(instance)
    charge_spot, y_spot = solution_spot(instance, d)
    solution_initiale = encoder_solution(instance, d, charge_spot, y_spot, identity)
    cout_initial = cout_decisions(instance, d, solution_initiale.x, solution_initiale.y)
    cout_initial === nothing && error("La solution de secours SPOT viole les contraintes de l’instance")
    meilleur = Ref((solution=solution_initiale, cout=cout_initial, repli_spot=true))
    sur_amelioration === nothing || sur_amelioration(solution_initiale, cout_initial)
    if (max_iterations == 0 || secondes_lp == 0) && secondes_mip == 0
        return (; meilleur[]..., borne_lp=nothing, borne_inferieure=0.0, iterations=0,
                statut_lp=MOI.OPTIMIZE_NOT_CALLED, statut_mip=MOI.OPTIMIZE_NOT_CALLED,
                supports=count(>(0), charge_spot), reprises=length(y_spot))
    end

    afficher_progression(trace, "Initialisation de Gurobi et vérification de la licence…")
    environnement = Gurobi.Env()
    afficher_progression(trace, "Licence Gurobi chargée. Construction du maître linéaire…")
    optimiseur = () -> Gurobi.Optimizer(environnement)
    m = maitre(instance, d, optimiseur, trace)
    supports = [Dict{Support,Vector{VariableRef}}() for _ in instance.flux]
    reprises = Dict{Int,VariableRef}()
    for (f, flux) in enumerate(instance.flux)
        flux.volume == 0 && continue
        r = only(r for r in flux.routes if instance.routes[r].compagnie == instance.compagnie_spot)
        supports[f][(r, 0)] = ajouter_support!(m, instance, d, f, (r, 0))
    end

    borne_lp = nothing
    borne_inferieure = 0.0
    iterations = 0
    volumes_lp = nothing
    statut_lp = MOI.OPTIMIZE_NOT_CALLED
    tolerance = 1e-7
    debut_lp = time_ns()
    restant_lp() = Float64(secondes_lp) - (time_ns() - debut_lp) / 1e9
    for iteration in 1:max_iterations
        restant = restant_lp()
        if restant <= 0
            statut_lp = MOI.TIME_LIMIT
            break
        end
        isfinite(restant) && set_time_limit_sec(m.modele, restant)
        afficher_progression(trace, "LP ", iteration, " : résolution du maître…")
        optimize!(m.modele)
        statut_lp = termination_status(m.modele)
        if statut_lp == MOI.OTHER_ERROR || statut_lp == MOI.NUMERICAL_ERROR
            restant = restant_lp()
            if restant <= 0
                statut_lp = MOI.TIME_LIMIT
                break
            end
            trace && println("LP ", iteration, " : reprise avec le point intérieur après ", raw_status(m.modele))
            set_optimizer(m.modele, optimiseur)
            configurer_journal!(m.modele, trace)
            set_optimizer_attribute(m.modele, "Method", 2)
            isfinite(restant) && set_time_limit_sec(m.modele, restant)
            optimize!(m.modele)
            statut_lp = termination_status(m.modele)
        end
        if statut_lp != MOI.OPTIMAL
            trace && println("Arrêt de la tarification : ", raw_status(m.modele))
            break
        end
        iterations = iteration
        afficher_progression(trace, "LP ", iteration, " : calcul des coûts réduits…")
        volumes_lp = value.(m.volume)
        poids = dual.(m.objectif)
        nouveaux_supports, correction_supports = prix_supports(m, instance, d, supports, poids, tolerance)
        nouvelles_reprises, correction_reprises =
            prix_reprises(m, instance, d, reprises, poids, tolerance, lot_reprises)
        # Un support par flux et au plus reutil(t) unités de reprise par site.
        # Ces bornes limitent le gain que peuvent apporter les colonnes absentes.
        borne_inferieure = max(borne_inferieure,
                              dual_objective_value(m.modele) + correction_supports + correction_reprises)
        trace && println("LP ", iteration, " : ", UNITE_OBJECTIF * objective_value(m.modele),
                         " | +", length(nouveaux_supports), " supports, +",
                         length(nouvelles_reprises), " réutilisations")
        if isempty(nouveaux_supports) && isempty(nouvelles_reprises)
            borne_lp = UNITE_OBJECTIF * objective_value(m.modele)
            break
        end
        if restant_lp() <= 0
            statut_lp = MOI.TIME_LIMIT
            break
        end
        for (f, support) in nouveaux_supports
            supports[f][support] = ajouter_support!(m, instance, d, f, support)
        end
        for i in nouvelles_reprises
            reprises[i] = ajouter_reprise!(m, d, d.reprises[i])
        end
    end

    if secondes_mip == 0
        return (; meilleur[]..., borne_lp, borne_inferieure=UNITE_OBJECTIF * borne_inferieure,
                iterations, statut_lp, statut_mip=MOI.OPTIMIZE_NOT_CALLED,
                supports=sum(length, supports), reprises=length(reprises))
    end
    afficher_progression(trace, "Préparation du maître entier…")
    volumes_lp === nothing || completer_supports!(m, instance, d, supports, volumes_lp)
    set_optimizer_attribute(m.modele, "Method", -1)
    demarrage_spot!(m, instance, d, supports, reprises, charge_spot, y_spot, cout_initial)
    rendre_entier!(m, supports, reprises)
    if isfinite(secondes_mip)
        set_time_limit_sec(m.modele, Float64(secondes_mip))
    else
        unset_time_limit_sec(m.modele)
    end

    function considerer(lecture)
        solution = encoder_solution(instance, d, lecture.(m.volume), reprises, lecture)
        cout = cout_decisions(instance, d, solution.x, solution.y)
        if cout !== nothing && cout < meilleur[].cout - 1e-6
            sur_amelioration === nothing || sur_amelioration(solution, cout)
            meilleur[] = (; solution, cout, repli_spot=false)
        end
        return
    end
    erreur_callback = Ref{Any}(nothing)
    if sur_amelioration !== nothing
        function lors_solution(cb_data, cb_where::Cint)
            cb_where == Gurobi.GRB_CB_MIPSOL || return
            erreur_callback[] === nothing || return
            try
                Gurobi.load_callback_variable_primal(cb_data, cb_where)
                considerer(v -> callback_value(cb_data, v))
            catch erreur
                erreur_callback[] = erreur
                Gurobi.GRBterminate(cb_data.model)
            end
            return
        end
        MOI.set(m.modele, Gurobi.CallbackFunction(), lors_solution)
    end
    afficher_progression(trace, "Phase entière : recherche Gurobi (limite de ", secondes_mip, " s)…")
    optimize!(m.modele)
    erreur_callback[] === nothing || throw(erreur_callback[])
    statut = termination_status(m.modele)
    primal_status(m.modele) == MOI.FEASIBLE_POINT && considerer(value)
    return (; meilleur[]..., borne_lp, borne_inferieure=UNITE_OBJECTIF * borne_inferieure,
            iterations, statut_lp, statut_mip=statut,
            supports=sum(length, supports), reprises=length(reprises))
end

end # module
