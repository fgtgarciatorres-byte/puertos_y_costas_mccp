# Taller de diques

Herramienta web para estudiar Puertos y Costas: clima marítimo, propagación y rotura, dique en talud y dique de cajones, con fórmulas y sustituciones a la vista.

**Abrir:** https://fgtgarciatorres-byte.github.io/puertos_y_costas_mccp/

## Uso

1. Elige el emplazamiento en el mapa.
2. En *Clima marítimo*, usa un ajuste extremal publicado o carga un fichero de [Portus](https://portus.puertos.es/). El fichero se procesa en el navegador y no se envía a ningún servidor.
3. Define los tramos en *Propagación y rotura* y revisa los apartados de talud y cajones.
4. Descarga la memoria en *Normativa y memoria*.

## Archivos

| Archivo | Contenido |
|---|---|
| `index.html` | Estructura y estilos |
| `calc.js` | Motor de cálculo, sin interfaz |
| `app.js` | Formularios, mapa, gráficos y memoria |
| `costa.js` | Línea de costa simplificada |

No necesita compilación ni servidor.

## Datos

- Ajustes extremales: informes de Puertos del Estado. Sus condiciones no permiten ceder a terceros las series descargadas: no las subas a este repositorio.
- Costa: Natural Earth 1:10m, dominio público.

## Límites

Predimensionamiento con fines de estudio. No verifica hundimiento, estabilidad global, asientos ni armado del cajón, y no sustituye al modelo numérico ni al ensayo físico.
