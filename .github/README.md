# Cooling center: worth the walk?

An interactive map for New York City. For older adults in homes without air conditioning, it shows whether walking to the nearest cooling center lowers their heat strain on a given day, and when to leave.

**Open the map:** https://sy4232.github.io/261214-nyc-cooling-centers/

To run it locally: `python -m http.server 8765 --directory webmap`, then open http://localhost:8765.

- **This week:** the Open-Meteo forecast for today and the next seven days. Cooling centers count as open only on days that meet NYC's activation criterion (heat index ≥ 95 °F on two days in a row, or ≥ 100 °F).
- **Past heat waves:** 2022–2026 days that met the criterion in the NYC Health daily series, with Open-Meteo (ERA5) weather.
- The best time to leave is chosen per destination center, because centers keep different hours.

## Files

| Path | Contents |
|---|---|
| `webmap/index.html` | Map and interface (Leaflet) |
| `webmap/model.js` | Body-temperature and indoor-temperature model (JavaScript port of the paper's model) |
| `webmap/weather.js` | Open-Meteo download, sun position, mean radiant temperature on each route |
| `webmap/data/ccp_live_static.js` | Routes, homes, centers with opening hours, NTA polygons, past heat-wave dates. No weather data |
| `01_python/cc121_route_horizon.py`, `cc122_webmap_live_data.py` | Scripts that build the static data (they need the full research pipeline's inputs, not included) |
| `webmap/test_live.js` | Node check of the weather pipeline |

## Data sources

Weather: [Open-Meteo](https://open-meteo.com/) (CC BY 4.0). Cooling centers, NTA boundaries and heat-day series: NYC Open Data and NYC Health ([EHDP-data](https://github.com/nychealth/EHDP-data)). Basemap: Esri.

This is a research model, not advice for a particular person. In a heat emergency, call 911. To find an open cooling center, call 311.
