from collections import defaultdict
from math import floor


class SpatialHash2D:
    def __init__(self, min_dist):
        
        self.min_dist = min_dist
        
        self.min_dist_sq = min_dist ** 2
        
        self.grid = defaultdict(list)

    def _key(self, x, y):
        
        return (
            floor(x / self.min_dist),
            floor(y / self.min_dist),
        )

    def is_valid(self, candidate):
        
        x, y = int(candidate[0]), int(candidate[1])
        
        gx, gy = self._key(x, y)

        for dx in (-1, 0, 1):
            
            for dy in (-1, 0, 1):
                
                neighbors = self.grid.get((gx + dx, gy + dy), ())

                for px, py in neighbors:
            
                    dist_sq = (x - px)**2 + (y - py)**2

                    if dist_sq < self.min_dist_sq:
                        return False

        return True

    def add(self, candidate):
        
        x, y = int(candidate[0]), int(candidate[1])
        
        self.grid[self._key(x, y)].append((x, y))