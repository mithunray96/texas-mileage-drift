# Getting the data

## Crash records

1. Open https://cris.dot.state.tx.us/public/Query/app/home and create a new query. Read and accept the disclaimer.
2. Query type: crashes. Location: all of Texas.
3. Additional filter: Crash Severity is in K (Fatal Injury), A (Suspected Serious Injury).
4. The tool limits each result to 75,000 crashes. Run it twice: 2021 to 2023, then 2024 to 2025.
5. View the results, choose *Create an Attribute List*, select these columns, and export to CSV:
   Crash ID, Adjusted Roadway Part, At Intersection Flag, Construction Zone Flag, Control Section, County, Crash Severity,
   Crash Year, DFO, Direction of Traffic, Highway Alpha Suffix, Highway Number, Highway System, Intersection Related,
   Latitude, Longitude, On System Flag, Roadway Part.
6. Keep `my_list` in both file names. Do not open and save the files in Excel, which drops leading zeros.

The paper used exports of December 30, 2026, with 59,568 and 37,628 crashes. Crash IDs and coordinates are record-level data. Do not publish them.

## Roadway inventories

    python code/download_roads.py raw 2018 2020 2021 2024

This downloads on-system mainlane centerlines with measures from TxDOT's public services, about 12 MB for each year. The paper's copies had 159,398, 162,944, 167,495 and 174,211 sections. TxDOT's terms for the 2018, 2020 and 2021 editions do not allow passing the data to third parties without written consent. Contact: TPP-GIS@txdot.gov
