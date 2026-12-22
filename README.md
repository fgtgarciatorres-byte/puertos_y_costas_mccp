# Taller de diques

Herramienta web para estudiar Puertos y Costas: clima marítimo, propagación y rotura, dique en talud y dique de cajones, con fórmulas y sustituciones a la vista.

**Abrir:** https://fgtgarciatorres-byte.github.io/puertos_y_costas_mccp/

## Uso

1. Elige el emplazamiento en el mapa.
2. En *Clima marítimo*, usa los puntos SIMAR ya calculados frente a Telde, un ajuste publicado de una boya, o carga un fichero de [Portus](https://portus.puertos.es/). El fichero se procesa en el navegador y no se envía a ningún servidor.
3. Define los tramos en *Propagación y rotura* y revisa los apartados de talud y cajones.
4. Descarga la memoria en *Normativa y memoria*.

## Archivos

| Archivo | Contenido |
|---|---|
| `index.html` | Estructura y estilos |
| `calc.js` | Motor de cálculo, sin interfaz |
| `app.js` | Formularios, mapa, gráficos y memoria |
| `documento.js` | Redacta la memoria por capítulos y la muestra en pantalla |
| `libro.js` | Libro de Excel con las fórmulas del motor |
| `ooxml.js` | Escribe .docx y .xlsx sin librerías externas y convierte las fórmulas en ecuaciones |
| `anima.js` | Escenas animadas (canvas). Leen los resultados y no modifican el cálculo |
| `simar.js` | Resultados de los puntos SIMAR 4038009 y 4040010 (ajustes y estadísticas, sin las series) |
| `costa.js` | Línea de costa simplificada |

No necesita compilación ni servidor.

## Datos

- Series SIMAR y ajustes extremales de boyas: Puertos del Estado. Sus condiciones no permiten ceder a terceros las series descargadas: no las subas a este repositorio.
- Batimetría de Salinetas: perfil deducido del Modelo Topobatimétrico (Gobierno de Canarias, GRAFCAN) y de EMODnet Bathymetry (datos del IHM). Error de 2 a 3 m; no sustituye a un levantamiento.
- Costa: Natural Earth 1:10m, dominio público.

## Documento

El apartado *Documento* redacta la memoria para dique en talud, cajones o ambos, y la exporta a Word editable y a Excel. Lo marcado en amarillo lo completa el autor: función de la obra, plano en planta y alternativa elegida. En el Excel, las lecturas de ábaco y los valores iterativos son datos, no fórmulas: si cambia el temporal hay que repetir el cálculo en la herramienta.

## Animaciones

Altura y longitud de ola, zona de rotura, pesos, remonte, presiones, calado y coeficientes de seguridad salen del cálculo. La espuma, la forma de la voluta, qué bloque cae y la velocidad de los movimientos son ilustrativos: no es una simulación de fluidos. Con «reducir movimiento» activado en el sistema, arrancan en pausa.

## Límites

Predimensionamiento con fines de estudio. No verifica hundimiento, estabilidad global, asientos ni armado del cajón, y no sustituye al modelo numérico ni al ensayo físico.
