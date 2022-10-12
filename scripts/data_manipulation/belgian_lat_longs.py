from time import sleep
from typing import List

from argh import dispatch_command
from geopy.geocoders import Nominatim
from tqdm import tqdm


def main() -> None:
    need_coords = read_source("data/source_files/latlongs_to_fix.txt")
    # need_coords = ["Brussels", "Leuven", "gerbelwurgendey"]
    i = 0
    location_map = {}
    failed = []
    for loc in tqdm(need_coords, colour="green"):
        if i % 100 == 0:
            name = f"be_town_locs_{i//100}"
            geolocator = Nominatim(user_agent=name)
        sleep(1)
        location = geolocator.geocode(f"{loc}, Belgium")
        if location:
            location_map[loc] = (location.latitude, location.longitude)
        else:
            failed.append(loc)
        i += 1

    print("\n")
    print(f"Finished looking up locations, successfully found {len(location_map.keys())} coordinates!")
    print("\n")
    print("Failed to find coordinates for the following locations:")
    for l in failed:
        print(f"\t{l}")
    print("\n")
    print("Successfully identified the following coordinates:")
    for s in location_map.keys():
        print(f"{s}\t{location_map[s][0]}\t{location_map[s][1]}")

def read_source(fname: str) -> List[str]:
    """Read all the lines in a file into a list"""
    ls = []
    with open(fname, "r") as f:
        for line in f.readlines():
            ls.append(line.strip())
    return ls


if __name__=="__main__":
    dispatch_command(main)
