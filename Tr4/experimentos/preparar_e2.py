from pathlib import Path
r=Path(__file__).resolve().parents[1]
path=r/"pruebas/preparar_datos_control.py"
text=path.read_text(encoding="utf-8-sig")
old='    x8 = [float(history[-1][n]) for n in names]'
new=old+'\n    x2016 = [float(config["initial_state"][n]) for n in names] # Fuente directa: configuracion.json de F1.\n    assert x2016 == [float(history[0][n]) for n in names]'
assert text.count(old)==1
text=text.replace(old,new)
old='             "state_2024 = " + valor(x8),'
new=old+'\n             "state_2016 = " + valor(x2016),\n             "state_2016_source = " + valor(str(SOURCE / "configuracion.json")),'
assert text.count(old)==1
path.write_text(text.replace(old,new),encoding="utf-8-sig")
path=r/"configuracion_control.jl"
text=path.read_text(encoding="utf-8-sig")
old='    t0 = cfg.año_inicio-2016\n    i = findfirst(==(t0),data.history.t)'
new='''    t0 = cfg.año_inicio-2016
    if t0 == 0
        haskey(data.raw,"state_2016") ||
            error("E2 requiere las CI recuperadas directamente de configuracion.json")
        x2016 = data.raw["state_2016"]
        x2016 == data.history.x[1,:] || error("Las CI F1 y la referencia histórica no coinciden")
        return copy(x2016) # No usa x(8) ni renormaliza las condiciones de 2016.
    end
    i = findfirst(==(t0),data.history.t)'''
assert text.count(old)==1
path.write_text(text.replace(old,new),encoding="utf-8-sig")
path=r/"tr4_control_directo.jl"
text=path.read_text(encoding="utf-8-sig")
old='    guardar_csv(joinpath(folder,"contribuciones_costo.csv"),["component","value"],\n        [(name,parts[name]) for name in ("HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion")])'
new=old+'''
    indicator_names = ("HPV_f","HPV_m","LSIL","HSIL","CC")
    indicator_weights = (cfg.pesos.A_If,cfg.pesos.A_Im,cfg.pesos.A_L,cfg.pesos.A_H,cfg.pesos.A_C)
    # Recupera acumulados de flujos normalizados a partir de la cuadratura independiente.
    accumulated = [(name,parts[name]/weight) for (name,weight) in zip(indicator_names,indicator_weights)]
    guardar_csv(joinpath(folder,"incidencias_acumuladas.csv"),["indicator","normalized_accumulated"],accumulated)'''
assert text.count(old)==1
text=text.replace(old,new)
text=text.replace('"epidemiology_policy"=>"tasas constantes del último bloque F1 recalibrado",','"epidemiology_policy"=>"bloques históricos F1 hasta 2023; último bloque constante desde 2024",\n        "trajectory_status"=>cfg.año_inicio<2024 ? "contrafactual controlado; no histórico observado" : "intervención prospectiva desde el histórico F1",\n        "initial_state_source"=>cfg.año_inicio==2016 ? data.raw["state_2016_source"] : data.raw["source_history"],')
path.write_text(text,encoding="utf-8-sig")
print("Cambios mínimos aplicados; no se modificó f0_f1.jl.")

