import heapq
from collections import defaultdict, deque
import sys

class TransportGraph:
    def __init__(self):
        self.stations = []
        self.station_index = {}
        self.graph = defaultdict(list)
        self.edges = []
        self.distance_matrix = None
        
    def add_station(self, name):
        """Добавление станции в граф"""
        if name not in self.station_index:
            self.station_index[name] = len(self.stations)
            self.stations.append(name)
            
    def add_route(self, from_station, to_station, weight):
        """Добавление маршрута между станциями"""
        self.add_station(from_station)
        self.add_station(to_station)
        
        from_idx = self.station_index[from_station]
        to_idx = self.station_index[to_station]
        
        # Добавляем ребро в список смежности
        self.graph[from_idx].append((to_idx, weight))
        self.graph[to_idx].append((from_idx, weight))
        
        # Добавляем ребро в список всех рёбер
        self.edges.append((from_idx, to_idx, weight))
        
    def shortest_path_Dijkstra(self, start_station):
        """Алгоритм Дейкстры для поиска кратчайших путей"""
        if start_station not in self.station_index:
            return {}
            
        start_idx = self.station_index[start_station]
        n = len(self.stations)
        dist = [float('inf')] * n
        dist[start_idx] = 0
        visited = [False] * n
        
        heap = [(0, start_idx)]
        
        while heap:
            current_dist, u = heapq.heappop(heap)
            
            if visited[u]:
                continue
                
            visited[u] = True
            
            for v, weight in self.graph[u]:
                if not visited[v] and dist[v] > current_dist + weight:
                    dist[v] = current_dist + weight
                    heapq.heappush(heap, (dist[v], v))
        
        # Формируем результат
        result = {}
        for i, station in enumerate(self.stations):
            if dist[i] != float('inf'):
                result[station] = dist[i]
                
        return result
    
    def shortest_path_BellmanFord(self, start_station):
        """Алгоритм Беллмана-Форда для поиска кратчайших путей"""
        if start_station not in self.station_index:
            return {}
            
        start_idx = self.station_index[start_station]
        n = len(self.stations)
        dist = [float('inf')] * n
        dist[start_idx] = 0
        
        # Релаксация рёбер n-1 раз
        for _ in range(n - 1):
            updated = False
            for u, v, weight in self.edges:
                if dist[u] != float('inf') and dist[v] > dist[u] + weight:
                    dist[v] = dist[u] + weight
                    updated = True
                if dist[v] != float('inf') and dist[u] > dist[v] + weight:
                    dist[u] = dist[v] + weight
                    updated = True
            if not updated:
                break
        
        # Проверка на отрицательные циклы
        for u, v, weight in self.edges:
            if (dist[u] != float('inf') and dist[v] > dist[u] + weight or
                dist[v] != float('inf') and dist[u] > dist[v] + weight):
                raise ValueError("Граф содержит отрицательный цикл")
        
        # Формируем результат
        result = {}
        for i, station in enumerate(self.stations):
            if dist[i] != float('inf'):
                result[station] = dist[i]
                
        return result
    
    def all_pairs_shortest_paths_FloydWarshall(self):
        """Алгоритм Флойда-Уоршелла для всех пар вершин"""
        n = len(self.stations)
        
        # Инициализация матрицы расстояний
        dist = [[float('inf')] * n for _ in range(n)]
        
        for i in range(n):
            dist[i][i] = 0
            
        for u, v, weight in self.edges:
            dist[u][v] = weight
            dist[v][u] = weight
            
        # Алгоритм Флойда-Уоршелла
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    if dist[i][k] != float('inf') and dist[k][j] != float('inf'):
                        if dist[i][j] > dist[i][k] + dist[k][j]:
                            dist[i][j] = dist[i][k] + dist[k][j]
        
        self.distance_matrix = dist
        return dist

class NetworkOptimizer:
    def __init__(self, transport_graph):
        self.graph = transport_graph
        
    def find(self, parent, i):
        """Вспомогательная функция для поиска корня множества"""
        if parent[i] == i:
            return i
        return self.find(parent, parent[i])
    
    def union(self, parent, rank, x, y):
        """Объединение двух множеств"""
        xroot = self.find(parent, x)
        yroot = self.find(parent, y)
        
        if rank[xroot] < rank[yroot]:
            parent[xroot] = yroot
        elif rank[xroot] > rank[yroot]:
            parent[yroot] = xroot
        else:
            parent[yroot] = xroot
            rank[xroot] += 1
    
    def minimum_spanning_tree_Kruskal(self):
        """Алгоритм Крускала для построения минимального остовного дерева"""
        n = len(self.graph.stations)
        result = []
        
        # Сортируем все рёбра по весу
        sorted_edges = sorted(self.graph.edges, key=lambda item: item[2])
        
        parent = [i for i in range(n)]
        rank = [0] * n
        
        i, e = 0, 0
        
        while e < n - 1 and i < len(sorted_edges):
            u, v, w = sorted_edges[i]
            i += 1
            
            x = self.find(parent, u)
            y = self.find(parent, v)
            
            if x != y:
                e += 1
                result.append((u, v, w))
                self.union(parent, rank, x, y)
        
        # Форматируем результат
        formatted_result = []
        total_weight = 0
        for u, v, w in result:
            station_u = self.graph.stations[u]
            station_v = self.graph.stations[v]
            formatted_result.append((station_u, station_v, w))
            total_weight += w
            
        return formatted_result, total_weight
    
    def minimum_spanning_tree_Prim(self):
        """Алгоритм Прима для построения минимального остовного дерева"""
        n = len(self.graph.stations)
        visited = [False] * n
        min_edge = [float('inf')] * n
        parent = [-1] * n
        
        min_edge[0] = 0
        heap = [(0, 0)]  # (вес, вершина)
        
        while heap:
            weight, u = heapq.heappop(heap)
            
            if visited[u]:
                continue
                
            visited[u] = True
            
            for v, edge_weight in self.graph.graph[u]:
                if not visited[v] and edge_weight < min_edge[v]:
                    min_edge[v] = edge_weight
                    parent[v] = u
                    heapq.heappush(heap, (edge_weight, v))
        
        # Форматируем результат
        result = []
        total_weight = 0
        for i in range(1, n):
            if parent[i] != -1:
                station_u = self.graph.stations[parent[i]]
                station_v = self.graph.stations[i]
                weight = min_edge[i]
                result.append((station_u, station_v, weight))
                total_weight += weight
                
        return result, total_weight

def create_city_network():
    """Создание транспортной сети города на основе предоставленной матрицы"""
    tg = TransportGraph()
    
    # Добавляем станции
    stations = [
        "Центр. вокзал (ж/д)",
        "Пл. Ленина (метро)", 
        "Автостанция-1 (авт.)",
        "Университет (метро)",
        "Вокзал-Северный (ж/д)",
        "Автостанция-2 (авт.)",
        "Парковая (метро)",
        "Портовая (авт.)"
    ]
    
    # Добавляем маршруты согласно матрице
    routes = [
        ("Центр. вокзал (ж/д)", "Пл. Ленина (метро)", 1.2),
        ("Центр. вокзал (ж/д)", "Автостанция-1 (авт.)", 3.5),
        ("Центр. вокзал (ж/д)", "Вокзал-Северный (ж/д)", 4.0),
        
        ("Пл. Ленина (метро)", "Автостанция-1 (авт.)", 2.1),
        ("Пл. Ленина (метро)", "Университет (метро)", 0.8),
        ("Пл. Ленина (метро)", "Автостанция-2 (авт.)", 3.0),
        ("Пл. Ленина (метро)", "Парковая (метро)", 1.5),
        
        ("Автостанция-1 (авт.)", "Автостанция-2 (авт.)", 5.4),
        ("Автостанция-1 (авт.)", "Портовая (авт.)", 4.2),
        
        ("Университет (метро)", "Вокзал-Северный (ж/д)", 2.7),
        ("Университет (метро)", "Автостанция-2 (авт.)", 1.9),
        
        ("Вокзал-Северный (ж/д)", "Парковая (метро)", 3.3),
        ("Вокзал-Северный (ж/д)", "Портовая (авт.)", 6.0),
        
        ("Автостанция-2 (авт.)", "Парковая (метро)", 2.5)
    ]
    
    for from_station, to_station, weight in routes:
        tg.add_route(from_station, to_station, weight)
    
    return tg

def main():
    print("=" * 70)
    print("СИСТЕМА ПЛАНИРОВАНИЯ ГОРОДСКОЙ ТРАНСПОРТНОЙ СЕТИ")
    print("=" * 70)
    
    # Создаем транспортную сеть города
    tg = create_city_network()
    optimizer = NetworkOptimizer(tg)
    
    print("\n1. КРАТЧАЙШИЕ ПУТИ ОТ ЦЕНТРАЛЬНОГО ВОКЗАЛА (Дейкстра):")
    print("-" * 60)
    dijkstra_result = tg.shortest_path_Dijkstra("Центр. вокзал (ж/д)")
    for station, distance in sorted(dijkstra_result.items(), key=lambda x: x[1]):
        print(f"  {station}: {distance} км")
    
    print("\n2. КРАТЧАЙШИЕ ПУТИ ОТ ПЛ. ЛЕНИНА (Беллман-Форд):")
    print("-" * 60)
    try:
        bellman_result = tg.shortest_path_BellmanFord("Пл. Ленина (метро)")
        for station, distance in sorted(bellman_result.items(), key=lambda x: x[1]):
            print(f"  {station}: {distance} км")
    except ValueError as e:
        print(f"  Ошибка: {e}")
    
    print("\n3. МАТРИЦА КРАТЧАЙШИХ РАССТОЯНИЙ МЕЖДУ ВСЕМИ СТАНЦИЯМИ (Флойд-Уоршелл):")
    print("-" * 60)
    fw_matrix = tg.all_pairs_shortest_paths_FloydWarshall()
    
    # Выводим заголовок
    header = ["Станция"] + tg.stations
    print(f"{header[0]:<25}", end="")
    for station in header[1:]:
        print(f"{station[:10]:>10}", end="")
    print()
    
    # Выводим матрицу
    for i, station in enumerate(tg.stations):
        print(f"{station:<25}", end="")
        for j in range(len(tg.stations)):
            dist = fw_matrix[i][j]
            if dist == float('inf'):
                print(f"{'∞':>10}", end="")
            else:
                print(f"{dist:>10.1f}", end="")
        print()
    
    print("\n4. МИНИМАЛЬНАЯ ТРАНСПОРТНАЯ СЕТЬ (Крускал):")
    print("-" * 60)
    mst_kruskal, total_kruskal = optimizer.minimum_spanning_tree_Kruskal()
    print("Рёбра минимального остовного дерева:")
    for u, v, w in mst_kruskal:
        print(f"  {u} -- {v}: {w} км")
    print(f"Суммарный вес: {total_kruskal} км")
    
    print("\n5. МИНИМАЛЬНАЯ ТРАНСПОРТНАЯ СЕТЬ (Прим):")
    print("-" * 60)
    mst_prim, total_prim = optimizer.minimum_spanning_tree_Prim()
    print("Рёбра минимального остовного дерева:")
    for u, v, w in mst_prim:
        print(f"  {u} -- {v}: {w} км")
    print(f"Суммарный вес: {total_prim} км")
    
    print("\n6. АНАЛИЗ СЕТИ:")
    print("-" * 60)
    print(f"Всего станций: {len(tg.stations)}")
    print(f"Всего маршрутов: {len(tg.edges)}")
    
    # Проверяем связность
    connected = len(mst_kruskal) == len(tg.stations) - 1
    print(f"Сеть связная: {'Да' if connected else 'Нет'}")
    
    print("\n" + "=" * 70)
    print("АНАЛИЗ ВЫПОЛНЕН УСПЕШНО!")
    print("=" * 70)

if __name__ == "__main__":
    main()
