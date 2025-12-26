#include <iostream>
#include <fstream>
#include <cmath>

using namespace std;

// Типы данных
using MatType = double;
using CalcType = double;//double

MatType *BUFF = nullptr;
int N, nums_quantity;
int di_i, ia_i, al_i, au_i, vect_i, y_i, x_i;
int BUFF_SIZE;

// ---------- Функции доступа (0-based) ----------
inline MatType &DI( int i ) { return BUFF[di_i + i]; }
inline MatType &IA( int i ) { return BUFF[ia_i + i]; }
inline MatType &AL( int i ) { return BUFF[al_i + i]; }
inline MatType &AU( int i ) { return BUFF[au_i + i]; }
inline MatType &VECT( int i ) { return BUFF[vect_i + i]; }
inline MatType &Y( int i ) { return BUFF[vect_i + i]; }
inline MatType &X( int i ) { return BUFF[vect_i + i]; }

MatType *readData( int &N, int &nums_quantity, int &di_i,
   int &ia_i, int &al_i, int &au_i,
   int &vect_i, int &BUFF_SIZE )
{
   ifstream fN( "dimentions.txt" ); // Открытие файла
   ifstream fdi( "di.txt" );
   ifstream fia( "ia.txt" );
   ifstream fal( "al.txt" );
   ifstream fau( "au.txt" );

   if ( !fN || !fdi || !fia || !fal || !fau ) 
   {
      cerr << "File open error!" << endl;
      return nullptr;
   }

   fN >> N; //Чтение n- размерность

   int *ia_tmp = new int[N + 1]; // Временный массив
   for ( int i = 0; i < N + 1; i++ ) fia >> ia_tmp[i];
   nums_quantity = ia_tmp[N]; // Количетсво не нулевых значений

   BUFF_SIZE = N + ( N + 1 ) + nums_quantity + nums_quantity + N;
   MatType *BUFF = new MatType[BUFF_SIZE] { 0 };//Размер массива для хранения А

   di_i = 0;
   for ( int i = 0; i < N; i++ ) fdi >> BUFF[di_i + i];

   ia_i = di_i + N;
   for ( int i = 0; i < N + 1; i++ ) BUFF[ia_i + i] = ia_tmp[i];

   al_i = ia_i + N + 1; // +1 для высчета кол-ва элементов
   for ( int i = 0; i < nums_quantity; i++ ) fal >> BUFF[al_i + i];

   au_i = al_i + nums_quantity;
   for ( int i = 0; i < nums_quantity; i++ ) fau >> BUFF[au_i + i];
   
   vect_i = au_i + nums_quantity;

   delete[ ]ia_tmp;
   return BUFF;
}

void out( )
{

   /* cout << "Di:";
    for ( int i = 0; i < N; i++ ) cout << DI( i ) << ' ';

    cout << '\n' << "ia:";
    for ( int i = 0; i < N + 1; i++ ) cout << IA( i ) << ' ';

    cout << '\n' << "AL:";
    for ( int i = 0; i < nums_quantity; i++ ) cout << AL( i ) << ' ';

    cout << '\n' << "AU:";
    for ( int i = 0; i < nums_quantity; i++ ) cout << AU( i ) << ' ';*/

   cout << '\n' << "VECT:";
   for ( int i = 0; i < N; i++ ) cout << Y( i ) << ' ';

}

void Forvard( ) 
{
   for ( int i = 0; i < N; i++ )
   {
      CalcType sum = 0;
      for ( int ja = IA( i ), j = 0; ja < IA( i + 1 ); ja++, j++ )
         sum += AL( ja ) * Y( j );

      Y( i ) = ( VECT( i ) - sum ) / DI( i );
   }
}

void Backvard( ) 
{
   for ( int i = N - 1; i >= 0; i-- )
   {
      CalcType sum = 0;
      for ( int j = N - 1; j > i; j-- )
      {
         int k = j - i;
         if ( IA( j + 1 ) - IA( j ) >= j - i ) // проверка на то, есть ли элемент в профиле
         {
            sum += AU( IA( j + 1 ) - k ) * Y( j );
         }
      }
      X( i ) = ( VECT( i ) - sum ) / DI( i );
   }
}

bool Check_AU( int jb, int i, int j )
{
   int len_U = IA( j + 1 ) - IA( j );
   int len_L = IA( i + 1 ) - IA( i ) - 1;
   if ( len_U == len_L ) return 1;
   if ( j - jb > len_U ) return 0;
   return 1;
}

void A_rebild_to_LU( )
{

   for ( int i = 0; i < N; i++ ) //с первой строки | с первого столбца
   {
      //Сумма L ik * U ki
      CalcType sum_L_ik_U_ki = 0;
      for ( int ja = IA( i ); ja < IA( i + 1 ); ja++ )
      {
         int j = i - ( IA( i + 1 ) - ja );
         // вычисляем AL(i,j) 
         CalcType sum = 0;
         for ( int jb = IA( i ), jc = IA( j ); jb < ja; jb++, jc++ )
         {
            if ( Check_AU( jb - IA( i ), i, j ) )//функция проверки
               sum += AL( jb ) * AU( jc );     // произведение L(i,k) и U(k,j)
         }
         AL( ja ) = ( AL( ja ) - sum ) / DI( j );

         sum = 0;
         for ( int jb = IA( j ), jc = IA( i ); jc < ja; jb++, jc++ )
         {
            if ( Check_AU( jb - IA( j ), i, j ) )//функция проверки
               sum += AL( jb ) * AU( jc );     // произведение L(i,k) и U(k,j)
         }
         AU( ja ) = ( AU( ja ) - sum ) / DI( j );// для верхнего треугольника i = j формат  
         //перемножение получившихся значений и добавление в сумму
         sum_L_ik_U_ki += AL( ja ) * AU( ja );
      }
      // 1.1 Диагональные
      DI( i ) = sqrt( DI( i ) - sum_L_ik_U_ki );

   }
}
//Собственные значения

void MatVec( MatType *x, MatType *y )
{
   for ( int i = 0; i < N; i++ )
   {
      y[i] = DI( i ) * x[i];
      for ( int ja = IA( i ); ja < IA( i + 1 ); ja++ )
      {
         int j = i - ( IA( i + 1 ) - ja );
         y[i] += AL( ja ) * x[j];
         y[j] += AU( ja ) * x[i];
      }
   }
}

MatType Dot( MatType *a, MatType *b )
{
   MatType s = 0;
   for ( int i = 0; i < N; i++ )
      s += a[i] * b[i];
   return s;
}

MatType Norm( MatType *x )
{
   return sqrt( Dot( x, x ) );
}

MatType PowerMethod( int maxIter = 1000, MatType eps = 1e-6 )
{
   MatType *x = new MatType[N];
   MatType *y = new MatType[N];

   for ( int i = 0; i < N; i++ )
      x[i] = 1.0;

   MatType lambda = 0, lambda_prev;

   for ( int k = 0; k < maxIter; k++ )
   {
      MatVec( x, y );
      lambda_prev = lambda;
      lambda = Dot( x, y ) / Dot( x, x );

      MatType nrm = Norm( y );
      for ( int i = 0; i < N; i++ )
         x[i] = y[i] / nrm;

      if ( fabs( lambda - lambda_prev ) < eps )
         break;
   }

   delete[ ] x;
   delete[ ] y;
   return lambda;
}

MatType InversePowerMethod( int maxIter = 1000, MatType eps = 1e-6 )
{
   MatType *x = new MatType[N];
   MatType *y = new MatType[N];

   for ( int i = 0; i < N; i++ )
      x[i] = 1.0;

   MatType mu = 0, mu_prev;

   for ( int k = 0; k < maxIter; k++ )
   {
      // Решаем A y = x через LU
      for ( int i = 0; i < N; i++ )
         VECT( i ) = x[i];

      Forvard( );
      Backvard( );

      for ( int i = 0; i < N; i++ )
         y[i] = X( i );

      mu_prev = mu;
      mu = Dot( x, y ) / Dot( x, x );

      MatType nrm = Norm( y );
      for ( int i = 0; i < N; i++ )
         x[i] = y[i] / nrm;

      if ( fabs( mu - mu_prev ) < eps )
         break;
   }

   delete[ ] x;
   delete[ ] y;
   return 1.0 / mu;
}

int main( )
{
   BUFF = readData( N, nums_quantity, di_i,
      ia_i, al_i, au_i,
      vect_i, BUFF_SIZE );
   if ( !BUFF ) return 1;

   MatType lambda_max = PowerMethod( );

   //A_rebild_to_LU( );

   MatType lambda_min = InversePowerMethod( );

   cout << "Max eigenvalue = " << lambda_max << endl;
   cout << "Min eigenvalue = " << lambda_min << endl;

   delete BUFF;
}
