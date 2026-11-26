module KiroInstances

using JSON

export Instance, Port, Site, Compagnie, Flux, Route, Scenario, lire_instance

struct Position
    lat::Float64
    lon::Float64
end

struct Port
    id::Int
    code::String
    nom::String
    capacite_manutention::Int
    position::Position
end

struct Site
    id::Int
    nom::String
    position::Position
    capacite_reutilisation::Int
    cout_routier::Dict{Int,Float64} # indice du port => USD par conteneur
end

struct Compagnie
    id::Int
    nom::String
    cout_fixe::Float64
    capacite_transport::Int
    max_sites::Int
end

struct Flux
    id::Int
    site_depart::Int
    site_arrivee::Int
    volume::Int
    routes::Vector{Int}
end

struct Route
    id::Int
    flux::Int
    compagnie::Int
    port_depart::Int
    port_arrivee::Int
    cout_maritime::Float64
    cout_camion_depart::Float64
    cout_camion_arrivee::Float64
end

struct Scenario
    id::Int
    routes_indisponibles::BitSet
end

struct Instance
    nom::String
    alpha::Float64
    unite_volume::String
    unite_cout::String
    description::String
    ports::Vector{Port}
    sites::Vector{Site}
    compagnies::Vector{Compagnie}
    flux::Vector{Flux}
    routes::Vector{Route}
    scenarios::Vector{Scenario}
    compagnie_spot::Int
    port_spot::Int
    scenarios_nominaux::Vector{Int}
end

invalide(champ, message) = throw(ArgumentError("$champ : $message"))

function champ(objet, nom, chemin)
    objet isa AbstractDict || invalide(chemin, "objet JSON attendu")
    haskey(objet, nom) || invalide("$chemin.$nom", "champ manquant")
    return objet[nom]
end

function tableau(valeur, chemin)
    valeur isa AbstractVector || invalide(chemin, "tableau JSON attendu")
    return valeur
end

function chaine(objet, nom, chemin)
    valeur = champ(objet, nom, chemin)
    valeur isa AbstractString || invalide("$chemin.$nom", "chaîne attendue")
    return String(valeur)
end

function entier(valeur, chemin)
    valeur isa Integer && !(valeur isa Bool) && 0 <= valeur <= typemax(Int) ||
        invalide(chemin, "entier positif ou nul attendu")
    return Int(valeur)
end

entier(objet, nom, chemin) = entier(champ(objet, nom, chemin), "$chemin.$nom")

function nombre(objet, nom, chemin)
    valeur = champ(objet, nom, chemin)
    valeur isa Real && !(valeur isa Bool) ||
        invalide("$chemin.$nom", "nombre attendu")
    resultat = Float64(valeur)
    isfinite(resultat) || invalide("$chemin.$nom", "nombre fini attendu")
    return resultat
end

function cout(objet, nom, chemin)
    valeur = nombre(objet, nom, chemin)
    valeur >= 0 || invalide("$chemin.$nom", "coût positif ou nul attendu")
    return valeur
end

function position(objet, chemin)
    loc = champ(objet, "loc", chemin)
    return Position(nombre(loc, "lat", "$chemin.loc"), nombre(loc, "lon", "$chemin.loc"))
end

function reference(valeur, taille, chemin)
    id = entier(valeur, chemin)
    id < taille || invalide(chemin, "identifiant $id hors limites (taille $taille)")
    return id + 1
end

function reference(objet, nom, taille, chemin)
    return reference(champ(objet, nom, chemin), taille, "$chemin.$nom")
end

function references(objet, nom, taille, chemin)
    chemin_liste = "$chemin.$nom"
    valeurs = tableau(champ(objet, nom, chemin), chemin_liste)
    indices = Int[reference(v, taille, "$chemin_liste[$(i - 1)]") for (i, v) in enumerate(valeurs)]
    allunique(indices) || invalide(chemin_liste, "identifiants en double")
    return indices
end

function lire_liste(construire, ::Type{T}, brut, tailles, nom) where {T}
    objets = tableau(champ(brut, nom, "instance"), nom)
    annonce = entier(tailles, nom, "meta.sizes")
    annonce == length(objets) ||
        invalide("meta.sizes.$nom", "$annonce annoncé(s), $(length(objets)) lu(s)")
    resultat = Vector{T}(undef, length(objets))
    for (i, objet) in enumerate(objets)
        chemin = "$nom[$(i - 1)]"
        id = entier(objet, "id", chemin)
        id == i - 1 || invalide("$chemin.id", "identifiant attendu : $(i - 1)")
        resultat[i] = construire(objet, id, chemin)
    end
    return resultat
end

function trouver_spot(predicat, objets, collection)
    indices = findall(predicat, objets)
    length(indices) == 1 || invalide(collection, "exactement une entrée SPOT attendue")
    return only(indices)
end

"""
    lire_instance(chemin::AbstractString) -> Instance

Lit une instance KIRO 2026. Les champs `id` gardent les identifiants du JSON
(base 0). Toutes les références entre objets sont des indices Julia (base 1).
Les chemins utilisés dans les erreurs suivent la numérotation du JSON.
"""
function lire_instance(chemin::AbstractString)
    brut = JSON.parsefile(chemin)
    meta = champ(brut, "meta", "instance")
    tailles = champ(meta, "sizes", "meta")
    unites = champ(meta, "units", "meta")
    alpha = nombre(meta, "alpha", "meta")
    0 <= alpha <= 1 || invalide("meta.alpha", "valeur attendue entre 0 et 1")

    ports = lire_liste(Port, brut, tailles, "ports") do objet, id, path
        Port(id, chaine(objet, "code", path), chaine(objet, "name", path),
             entier(objet, "manut", path), position(objet, path))
    end
    port_spot = trouver_spot(p -> p.code == "SPOT", ports, "ports")

    sites = lire_liste(Site, brut, tailles, "sites") do objet, id, path
        liaisons = tableau(champ(objet, "ports", path), "$path.ports")
        couts = Dict{Int,Float64}()
        for (i, liaison) in enumerate(liaisons)
            champ_liaison = "$path.ports[$(i - 1)]"
            port = reference(liaison, "port", length(ports), champ_liaison)
            haskey(couts, port) && invalide("$champ_liaison.port", "port en double")
            couts[port] = cout(liaison, "cost", champ_liaison)
        end
        haskey(couts, port_spot) || invalide("$path.ports", "liaison vers SPOT manquante")
        Site(id, chaine(objet, "name", path), position(objet, path),
             entier(objet, "reutil", path), couts)
    end

    compagnies = lire_liste(Compagnie, brut, tailles, "carriers") do objet, id, path
        Compagnie(id, chaine(objet, "name", path), cout(objet, "fixed_cost", path),
                  entier(objet, "trans", path), entier(objet, "sites", path))
    end
    compagnie_spot = trouver_spot(m -> m.nom == "SPOT", compagnies, "carriers")
    compagnies[compagnie_spot].cout_fixe == 0 ||
        invalide("carriers[$(compagnie_spot - 1)].fixed_cost", "coût fixe de SPOT attendu à zéro")

    nombre_routes = entier(tailles, "routes", "meta.sizes")
    flux = lire_liste(Flux, brut, tailles, "flows") do objet, id, path
        Flux(id, reference(objet, "t_dep", length(sites), path),
             reference(objet, "t_arr", length(sites), path), entier(objet, "n", path),
             references(objet, "routes", nombre_routes, path))
    end

    routes = lire_liste(Route, brut, tailles, "routes") do objet, id, path
        f = reference(objet, "flow", length(flux), path)
        m = reference(objet, "carrier", length(compagnies), path)
        p_dep = reference(objet, "p_dep", length(ports), path)
        p_arr = reference(objet, "p_arr", length(ports), path)
        if m == compagnie_spot
            p_dep == p_arr == port_spot ||
                invalide(path, "une route SPOT doit partir du port virtuel et y arriver")
        elseif p_dep == port_spot || p_arr == port_spot
            invalide(path, "le port virtuel est réservé à SPOT")
        end
        depart = sites[flux[f].site_depart].cout_routier
        arrivee = sites[flux[f].site_arrivee].cout_routier
        haskey(depart, p_dep) || invalide("$path.p_dep", "port inaccessible depuis le site de départ")
        haskey(arrivee, p_arr) || invalide("$path.p_arr", "port inaccessible depuis le site d’arrivée")
        Route(id, f, m, p_dep, p_arr, cout(objet, "cost", path), depart[p_dep], arrivee[p_arr])
    end

    routes_listees = falses(length(routes))
    for (f, demande) in enumerate(flux)
        for r in demande.routes
            routes[r].flux == f ||
                invalide("flows[$(demande.id)].routes", "la route $(routes[r].id) appartient à un autre flux")
            routes_listees[r] = true
        end
        count(r -> routes[r].compagnie == compagnie_spot, demande.routes) == 1 ||
            invalide("flows[$(demande.id)].routes", "exactement une route SPOT attendue")
    end
    absente = findfirst(!, routes_listees)
    if absente !== nothing
        invalide("routes[$(routes[absente].id)].flow", "route absente de la liste de son flux")
    end

    scenarios = lire_liste(Scenario, brut, tailles, "scenarios") do objet, id, path
        indisponibles = references(objet, "routes", length(routes), path)
        any(r -> routes[r].compagnie == compagnie_spot, indisponibles) &&
            invalide("$path.routes", "une route SPOT ne peut pas être indisponible")
        Scenario(id, BitSet(indisponibles))
    end
    nominaux = findall(s -> isempty(s.routes_indisponibles), scenarios)
    isempty(nominaux) && invalide("scenarios", "au moins un scénario nominal attendu")

    return Instance(chaine(meta, "name", "meta"), alpha,
                    chaine(unites, "volume", "meta.units"), chaine(unites, "cost", "meta.units"),
                    chaine(meta, "description", "meta"), ports, sites, compagnies, flux, routes,
                    scenarios, compagnie_spot, port_spot, nominaux)
end

end # module
