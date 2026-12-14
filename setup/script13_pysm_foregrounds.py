import pysm3
from astropy.config.paths import get_cache_dir_path

cache_dir = get_cache_dir_path()
print(f"Astropy cache directory: {cache_dir}", flush=True)

print("Downloading PySM templates...", flush=True)
sky = pysm3.Sky(nside=64, preset_strings=["f1", "s1", "d1", "a1", "c1"])
del sky

print("PySM templates downloaded!", flush=True)
