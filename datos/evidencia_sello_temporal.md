# Evidencia del sello temporal de la pre-especificación

**Capturada el 2026-12-11 (decimoséptima sesión), antes de tocar la historia
del repositorio.** Importa capturarla ahora porque **la API de eventos de
GitHub solo retiene unos 90 días**: esta evidencia deja de ser recuperable
hacia principios de marzo de 2027.

## El problema que resuelve

La Tabla 1 del manuscrito cita el commit `3c727c4` como único sello temporal
verificable de la pre-especificación. Eso ataba el sello al SHA, y por tanto
hacía creer que purgar la historia (para sacar los SMILES de los compuestos
propios) destruía la evidencia. **No es así.**

Un SHA es solo un nombre. Lo que fecha el commit son dos cosas, y ninguna es
el SHA:

1. **La fecha del propio commit**, que `git-filter-repo` conserva al reescribir.
   Cambia el SHA, no la fecha.
2. **El registro de eventos de GitHub**, que es de un tercero y que el dueño del
   repositorio no puede fijar.

## Lo que registra GitHub (API pública de eventos, leída el 11 dic 2026)

    GET https://api.github.com/repos/XxAragon120xX/pfht1-selectividad-benchmark/events
    GET https://api.github.com/users/XxAragon120xX/events/public

| evento | fecha (UTC) | contenido |
|---|---|---|
| `CreateEvent` | **2026-12-05T16:55:27Z** | creación del repositorio y de la rama `main` |
| `PushEvent` | **2026-12-08T19:50:05Z** | `before: 3c727c4` → `head: 6cf1035` |
| `PushEvent` | 2026-12-11T10:35:39Z | `before: 5934e75` → `head: 4034d1c` |
| `PushEvent` | 2026-12-11T10:39:09Z | `before: 4034d1c` → `head: 5f00f4d` |

**La línea que importa es la segunda.** El campo `before` de ese empuje dice que
`3c727c4` **era la cabeza del remoto antes del 8 dic a las 19:50 UTC**. Eso lo
escribió GitHub, no nosotros.

Metadatos del repositorio en la misma lectura: `created_at`
**2026-12-05T16:55:09Z**, y la fecha de autor de `3c727c4` es
**2026-12-05T16:50:33Z**, o sea el commit local cuatro minutos y medio antes de
crear el repositorio, que es lo normal.

## Qué se puede afirmar, y qué no

**Se puede afirmar:** un registro de GitHub, independiente de nosotros, sitúa
`3c727c4` en el remoto **no más tarde del 8 dic de 2026**. La fecha propia del
commit dice 5 dic 16:50:33 UTC, y es coherente con la creación del repositorio
seis minutos después.

**No se puede afirmar** que el 5 dic esté certificado por un tercero: las fechas
de un commit de git las pone quien commitea. Lo que certifica GitHub es el 8 dic.
El manuscrito ya es honesto en esto y dice que entre el 2 y el 5 de diciembre el
lector tiene nuestra palabra; esta evidencia **mejora** eso, porque añade un
límite superior de tercero (el 8 dic) que antes no estaba declarado.

**Y la consecuencia práctica:** reescribir la historia para purgar los SMILES
**no destruye esta evidencia**. Lo único que hay que hacer es actualizar en la
Tabla 1 el SHA citado por el nuevo, y añadir el límite del 8 dic con su
advertencia de retención de 90 días.

## Estado de exposición, misma lectura

| señal | valor |
|---|---|
| forks | **0** |
| `network_count` | **0** |
| stars | **0** |
| watchers / suscriptores | **0** |
| visibilidad | pública desde 2026-12-05T16:55:09Z |

**Cero forks es el dato decisivo**, porque un fork conserva la historia aunque
se reescriba la propia y su dueño es el único que puede limpiarlo.

`HEAD` ya está limpio: `scripts/prep_ext.py`, `scripts/analyze_ext.py` y
`resultados/selectivity_table.csv` en `HEAD` no contienen ninguna cadena tipo
SMILES ni las claves de los seis compuestos. El commit `4034d1c` (11 dic 10:35)
**sí se empujó**, contra lo que dice el RESUMEN. En `3c727c4` las seis claves y
sus seis estructuras siguen presentes.

*(La comprobación se hizo contando coincidencias y claves, sin imprimir ninguna
estructura.)*
