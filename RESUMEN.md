# Por qué importa el ahorro en el problema 719

**Resultado parcial.** Para grupos suficientemente grandes hemos encontrado una forma de garantizar un ahorro que crece al menos como la raíz cúbica de su tamaño. Falta la revisión externa. La pregunta de Erdős y Sauer para todos los tamaños sigue abierta.

## Una lista de equipos

Imagina una competición en la que se han inscrito muchos equipos de cuatro personas. Se quiere publicar una lista de tríos de modo que cada equipo tenga al menos uno de sus tríos en la lista. Un mismo trío puede servir para varios equipos.

Para hacerse una idea de la escala, se elige la mayor cantidad posible de equipos que no compartan ningún trío. Llamemos a esa cantidad $m$. Hacen falta al menos $m$ tríos. Y con $4m$ bastaría, pues al publicar los cuatro tríos de cada equipo elegido se cubren también todos los demás. Si un equipo no estuviera cubierto, podríamos añadirlo a la selección inicial.

La misma cuenta funciona con equipos de tamaño $k$ y subgrupos de tamaño $k-1$. El punto de partida es $km$.

## Qué mejora la prueba

Para $k$ grande, [Javi Lopez](https://github.com/Javilop/erdos-719-large-rank/blob/126dbd6f2eb681180f7837d8fc80ca2bd547385a/logarithm.pdf) ya había garantizado un ahorro de al menos una constante por $m\log k$. El nuevo argumento permite garantizar al menos una constante por $m\sqrt[3]{k}$, sin limitar cuántos equipos puede haber ni cuántos pueden compartir un mismo subgrupo.

La raíz cúbica termina creciendo más deprisa que el logaritmo. Las constantes y el punto a partir del que se cumple la nueva garantía importan mucho. El artículo no da un nuevo umbral numérico. El ejemplo de cuatro personas explica la pregunta y queda fuera de lo que esta prueba permite concluir.

## La idea que desbloqueó el cálculo

Hay dos sorteos distintos en la demostración. En el primero se marcan subgrupos que se podrían retirar de la lista. Repartimos la probabilidad entre opciones que compiten por un mismo sitio y después damos a cada una su propio sorteo.

El segundo sirve para comprobar que las reparaciones necesarias no salen demasiado caras. Si elegir una opción impide tomar la siguiente, la segunda llega a su turno con menos oportunidades. Por ejemplo, si la primera sale una de cada cinco veces, la segunda queda disponible cuatro de cada cinco. Para elegir la segunda un 30 % de las veces en total, basta darle un 37,5 % cuando sigue disponible. El reto matemático consiste en controlar esa compensación para una lista de cualquier tamaño.

## Qué queda pendiente

El problema original pide dividir colecciones en piezas sin repetir elementos de la colección. Para los tamaños grandes ya había una respuesta afirmativa. La nueva cota mejora el número de piezas que podemos garantizar en ese régimen. El principal caso pendiente es el de colecciones de tríos y piezas formadas por todos los tríos de un grupo de cuatro.

[Artículo completo](covers.pdf) · [Pruebas reproducibles y referencias](README.md) · [Enunciado de Erdős](https://erdosproblemaday.com/problem/719)
